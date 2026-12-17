"""Recompute manuscript comparisons from saved predictions, timing trials and Zenodo targets."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--data", type=Path, default=ROOT / "work/data")
parser.add_argument("--output", type=Path, default=ROOT / "work/extensions")
args = parser.parse_args()
if not __debug__:
    raise RuntimeError("Run without -O to enable integrity checks.")
args.output.mkdir(exist_ok=True, parents=True)


def read(name):
    return pd.read_csv(BASE / (name + ".csv"), float_precision="round_trip")


def compare(frame, path, keys):
    reference = read(path).set_index(keys).sort_index()
    result = frame.set_index(keys).sort_index()
    pd.testing.assert_index_equal(result.index, reference.index, exact=False)
    cols = list(result.columns)
    np.testing.assert_allclose(result[cols].astype(float), reference[cols].astype(float),
                               rtol=1e-7, atol=1e-6, equal_nan=True)
    frame.to_csv(args.output / (path.split("/")[-1] + ".csv"), index=False)


def exit_index(y, tau=1127):
    inside = np.abs(y[:, 1:]) < tau
    return np.where((y[:, 0] <= -tau) & inside.any(1), 352 + inside.argmax(1), -1)


def error(y):
    return np.sqrt(np.mean((y - target)**2, axis=1)).mean()


def timing(trials, time, setup, key, repeats):
    assert len(trials) == 5 * repeats and trials.fold.nunique() == 5
    assert trials.groupby("fold").size().eq(repeats).all()
    warm = trials.groupby("fold")[time].median().sum()
    return warm, warm + setup.groupby("fold")[key].first().sum().sum()


with np.load(BASE / "predictions.npz", allow_pickle=False) as bundle:
    data = {k: bundle[k] for k in bundle.files}
ids = data.pop("ids")
assert len(set(ids)) == 83
measured = {}
main = {}
for fold in range(5):
    with np.load(args.data / f"fold{fold}_measured.npz") as obs, np.load(
            ROOT / "evidence" / f"fold{fold}.npz") as pred:
        np.testing.assert_array_equal(obs["record_ids"], pred["record_ids"])
        np.testing.assert_array_equal(obs["sample_index"], np.arange(351, 501))
        for j, rid in enumerate(obs["record_ids"]):
            measured[rid] = obs["measured_uA"][j]
        for key in pred.files:
            if key.startswith(("prediction_", "queries_")):
                main.setdefault(key, {}).update(zip(obs["record_ids"], pred[key]))
target = np.stack([measured[i] for i in ids])
truth = exit_index(target)
assert sum(truth > 0) == 39
main = {k: np.stack([v[i] for i in ids]) for k, v in main.items()}

# Section 3.2: the interpolation nodes are exclusively the queried outputs.
rows = []
for path in ("Spread", "Start", "Exit", "Bisection"):
    mask = main["queries_" + path]
    y = main["prediction_" + path]
    assert mask[:, [0, -1]].all()
    grid = np.arange(150)
    redrawn = np.stack([np.interp(grid, grid[m], r[m]) for r, m in zip(y, mask)])
    dense = exit_index(main["prediction_C"])
    for label, values in [("original", y), ("reconnected", redrawn)]:
        e = exit_index(values)
        valid = (truth > 0) & (e > 0)
        rows.append(dict(strategy=path, curve=label, queries=mask.sum(),
                         matches=sum((e == dense) & (dense > 0)), common=sum(valid),
                         MAE_samples=np.abs(e[valid] - truth[valid]).mean(),
                         macro_RMSE_uA=error(values)))
assert [r["matches"] for r in rows] == [11, 21, 17, 17, 40, 40, 40, 40]
print(pd.DataFrame(rows))
pd.DataFrame(rows).to_csv(args.output / "reconstruction.csv", index=False)

# Figure 4: sum the within-fold medians. Individual batch medians are separate.
trials = read("batch_trials")
calls = read("batch_calls")
rates, times, stages = [], [], []
for size in (1, 2, 4, 8, 16):
    subset = trials[trials["size"] == size]
    total = {}
    ref = exit_index(data[f"{size}_C_curve"])
    for method, g in subset.groupby("method"):
        warm, total[method] = timing(g, "seconds", g, ["fit_s"], 3)
        key = f"{size}_{method}"
        n = data[key + "_queried"].sum()
        assert n == g.groupby("fold").query_rows.first().sum()
        e = exit_index(data[key + "_curve"])
        assert np.array_equal(e, exit_index(data[f"1_{method}_curve"]))
        valid = (truth > 0) & (e > 0)
        rates.append(dict(size=size, method=method, n=83, queries=n,
                          calls=g.groupby("fold").calls.first().sum(), warm_s=warm,
                          records_per_second=83/warm, same=sum((ref == e) & (ref > 0)),
                          dense_n=sum(ref > 0), dense_fp=sum((ref > 0) & (truth < 0)),
                          common_n=sum(valid), MAE_samples=np.abs(e[valid]-truth[valid]).mean(),
                          **{f"repeat_{k}_rate": 83/v for k,v in g.groupby("repeat").seconds.sum().items()}))
    times.append(dict(size=size, n=83, fit_s=subset.groupby("fold").fit_s.first().sum(),
                      exit_total_s=total["Exit"], dense_total_s=total["C"],
                      saved_s=total["C"]-total["Exit"], saved_pct=100*(1-total["Exit"]/total["C"])))
    g = calls[(calls["size"] == size) & (calls.method == "Exit")]
    first = int(np.ceil(16*g.n/128).sum())
    count = data[f"{size}_Exit_queried"].sum()
    stages.append(dict(size=size, first_predict_calls=first, second_predict_calls=g.calls.sum()-first,
                       actual_predict_calls=g.calls.sum(), query_rows=count,
                       extra_query_rows=count-83*16, triggered_records=g.triggers.sum()))
singles = calls[calls["size"] == 1].pivot(index=["fold","record_ids","triggers"],
                                         columns="method", values="median_s").reset_index()
singles = singles.rename(columns={"record_ids":"record_id","triggers":"triggered",
                                  "C":"dense_s","Exit":"exit_s"})
singles["saved_s"] = singles.dense_s - singles.exit_s
for records, name, keys in [(rates, "a_throughput", ["size","method"]),
                            (times, "b_total_time", ["size"]), (stages,"c_stage_calls",["size"]),
                            (singles.drop(columns=["B","Bisection"]), "d_single_pairs", ["fold","record_id"])]:
    compare(pd.DataFrame(records), "Fig4/Source/Fig4" + name, keys)


# Table 4 and Figure 5. The 150-label XGBoost benchmark has only a dense path.
ext = read("extended_trials")
cpu = read("cpu_trials")
setup = read("cpu_setup")
xgb = read("xgb150").set_index("record_id").loc[ids]
table, agreement, savings = [], [], []
shared = []
for task, model in [("P70","TabPFN"), ("P40","TabPFN"), ("P70","TabICLv2"),
                    ("P70","XGBoost150"), ("P70","RBF_SVR"), ("P70","Ridge"),
                    ("P70","XGBoost"), ("P70","RF")]:
    base = model in ["TabPFN","TabICLv2"]
    legacy = model == "XGBoost150"
    prefix = task + "_" + model
    name = {"TabPFN":"TabPFN v2","XGBoost150":"XGBoost"}.get(model, model)
    label = task + "   " + {"RF":"Random forest","RBF_SVR":"RBF SVR"}.get(name,name)
    stats = {}
    for path in (["Dense"] if legacy else ["Dense","Linear","Exit"]):
        if base or legacy:
            m = "XGBoost" if legacy else model
            key = "Exit_main" if path == "Exit" else path
            g = ext[(ext.task == task) & (ext.model == m) & (ext.method == key)]
            warm, total_time = timing(g, "seconds", g, ["fit_seconds"], 3)
            if legacy:
                np.testing.assert_array_equal(truth, xgb.measured_exit)
                e = xgb.predicted_exit.to_numpy()
                rmse, queries = xgb.rmse_uA.mean(), xgb.queries.mean()
            else:
                y = data[prefix+"_"+key+"_y"]
                e, rmse = exit_index(y), error(y)
                queries = data[prefix+"_"+key+"_mask"].sum()/83
        else:
            g = cpu[(cpu.model == model) & (cpu.method == path)]
            config = setup[(setup.model == model) & (setup.method == path)]
            w, t = timing(g, "total_ms", config, ["prepare_ms","fit_ms"], 21)
            warm, total_time = w/1000, t/1000
            y = data[model+"_"+path]
            e, rmse = exit_index(y), error(y)
            queries = 150 if path == "Dense" else 16
            if path == "Exit":
                queries += data[model+"_extra"].sum()/83
        if path == "Dense":
            ref = e
            if task == "P70" and (base or legacy):
                shared.append(e)
        valid = (truth > 0) & (e > 0)
        row = dict(predictor=name, labels=150 if legacy else 16, method=path,
                   queries=queries, RMSE_uA=rmse, dense_n=sum(ref > 0),
                   matches=sum((ref == e) & (ref > 0)) if (ref > 0).any() else np.nan,
                   TP=sum(valid), FP=sum((e>0)&(truth<0)), FN=sum((e<0)&(truth>0)),
                   TN=sum((e<0)&(truth<0)), common_n=sum(valid),
                   exit_MAE_samples=np.abs(e[valid]-truth[valid]).mean() if valid.any() else np.nan,
                   warm_s=warm, total_s=total_time)
        stats[path] = row
        for k in ("warm","total"):
            row[k+"_saved_pct"] = 100*(1-row[k+"_s"]/stats["Dense"][k+"_s"])
        if task == "P70":
            table.append(row)
    if not legacy:
        d, l, r = [stats[k] for k in ("Dense","Linear","Exit")]
        agreement.append(dict(setting=label,dense=r["dense_n"],linear=l["matches"],
                              refined=r["matches"],TP=r["TP"],FP=r["FP"],FN=r["FN"]))
        savings.append(dict(setting=label,dense_warm_s=d["warm_s"],exit_warm_s=r["warm_s"],
                            dense_total_s=d["total_s"],exit_total_s=r["total_s"],
                            warm_pct=r["warm_saved_pct"],total_pct=r["total_saved_pct"]))
common = (truth > 0) & (np.array(shared)>0).all(axis=0)
assert sum(common) == 28
print("Common-set MAE:", [abs(e[common]-truth[common]).mean() for e in shared])
compare(pd.DataFrame(table), "table4_reference", ["predictor","labels","method"])
compare(pd.DataFrame(agreement), "Fig5/Source/a_agreement", ["setting"])
compare(pd.DataFrame(savings), "Fig5/Source/b_savings", ["setting"])
thresholds = []
for task in ["P70","P40"]:
    for tau, suffix in [(1104.46,"low"),(1127,"main"),(1149.54,"high")]:
        ref = exit_index(data[task+"_TabPFN_Dense_y"], tau)
        e = exit_index(data[task+"_TabPFN_Exit_"+suffix+"_y"], tau)
        n, matches = sum(ref > 0), sum((e==ref)&(ref>0))
        thresholds.append(dict(task=task,tau=tau,n=n,matches=matches,percent=100*matches/n))
compare(pd.DataFrame(thresholds),"Fig5/Source/c_threshold",["task","tau"])
example = read("Fig5/Source/d_pair30")
j = list(ids).index(example.record_id.iloc[0])
for key in ("Dense","Exit_high"):
    np.testing.assert_allclose(example[key],data["P70_TabPFN_"+key+"_y"][j,example.sample_index-351])
print("Figure 4, Figure 5, Table 4 and the reconstruction check passed.")
