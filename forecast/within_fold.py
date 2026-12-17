"""Reproduce the within-fold plateau-length comparisons in Section 3.2."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from .settings import CONFIG, METHODS, ROOT

SUMMARY = ROOT / "work" / "summary"


def pair_differences(records):
    """Subtract the second exit index from the first, in ascending record-ID order."""
    expected = {
        (fold, rid, method)
        for fold, spec in CONFIG["splits"].items()
        for rid in spec["evaluation_record_ids"]
        for method in METHODS
    }
    keys = records[["fold", "record_id", "method"]]
    if len(records) != len(expected) or set(keys.itertuples(index=False, name=None)) != expected:
        raise ValueError("Expected one score per held-out sweep and strategy in the P70 folds.")

    by_record = records.groupby(["fold", "record_id"])["measured_exit_index"]
    if (by_record.nunique(dropna=False) != 1).any():
        raise ValueError("Measured exit indices disagree across strategies.")
    exits = records.pivot(index=["fold", "record_id"], columns="method",
                          values="predicted_exit_index")
    exits["Measured"] = by_record.first()
    # Missing indices denote no exit. Require a measured exit and all seven predictions.
    common = exits.dropna().sort_index()
    if len(common) != 39:
        raise ValueError("Expected 39 shared measured exits in the archived comparison.")

    rows = []
    for fold, block in common.groupby(level="fold"):
        for (first, a), (second, b) in combinations(block.droplevel("fold").iterrows(), 2):
            # The common starting index (351) cancels in the length difference.
            gaps = {key: int(a[key] - b[key]) for key in ("Measured", *METHODS)}
            rows.append(dict(fold=fold, first=first, second=second, **gaps))
    if len(rows) != 149:
        raise ValueError("Expected 149 within-fold pairs. Check the archived inputs.")
    return pd.DataFrame(rows)


def summarize(pairs, scope):
    """Keep the dense reference and the measured reference separate."""
    for ref in ("C", "Measured"):
        y = pairs[ref]
        for method in METHODS:
            x = pairs[method]
            error = (x - y).abs()
            yield dict(
                scope=scope, ref=ref, method=method, pairs=len(pairs),
                exactly_same_gap=(error == 0).sum(), changed_gap=(error != 0).sum(),
                mean_abs_gap_error=error.mean(), max_abs_gap_error=error.max(),
                same_order_or_tie=(np.sign(x) == np.sign(y)).sum(),
                reversal=(x * y < 0).sum(),
                created_tie=((x == 0) & (y != 0)).sum(),
                split_tie=((x != 0) & (y == 0)).sum(),
                both_tied=((x == 0) & (y == 0)).sum(),
                same_order_different_gap=((x * y > 0) & (x != y)).sum(),
            )


def main():
    path = SUMMARY / "record_metrics.csv"
    if not path.is_file():
        raise SystemExit("Run python -m forecast.recompute first.")
    pairs = pair_differences(pd.read_csv(path))
    rows = list(summarize(pairs, "within_fold"))
    for fold, block in pairs.groupby("fold"):
        rows.extend(summarize(block, fold))
    summary = pd.DataFrame(rows)
    pairs.to_csv(SUMMARY / "within_fold_pairs.csv", index=False)
    summary.to_csv(SUMMARY / "within_fold_summary.csv", index=False)
    print(summary.loc[summary.scope == "within_fold"].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
