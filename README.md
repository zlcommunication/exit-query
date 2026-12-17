# Exit-guided batch querying

Reproduction materials for *Faster current forecasting for perovskite memristors with exit-guided batch querying*.

**Built with PriorLabs-TabPFN.**

The algorithm evaluates 16 fixed anchors, identifies the first candidate plateau exit from the predicted currents, and pools the interior positions of the triggered intervals for one refinement round. It updates those positions with newly queried currents. A round can use multiple model calls when the batch limit is reached.

## Recompute the seven P70 strategies in Table 3

Use Python 3.12. Download [dataset.zip from Zenodo 17799630, version 2](https://zenodo.org/records/17799630). Save it at the repository root. Alternatively, pass the folder containing the two original workbooks to `--dataset`.

```sh
python -m pip install -r requirements.txt
python -m forecast.prepare_data --dataset dataset.zip
python -m forecast.recompute
```

The first command after installation prepares the original five development folds from `Figure 3(a).xlsx` and `Figure 3(d).xlsx` using the record IDs and workbook checksums in `protocol.json`. It writes the observed inputs and measured targets to separate files. The second command uses the archived out-of-fold predictions and timing trials in `evidence/` to regenerate:

| Output under `work/summary/` | Contents |
| --- | --- |
| `table2.csv` | Query counts, trajectory errors, event counts, localization and timing |
| `s3c_paired.csv` | Full-precision paired differences and 20,000-draw descriptive intervals |
| `s3_timing_by_fold.csv` | Fold-level query calls and median timing |
| `record_metrics.csv` | Queried indices, exit positions and errors by record and method |
| `timing_summary.json` | Same-run time savings with and without context fitting |

The archived run has 83 held-out records across five folds. At 1127 μA, exit-guided batch querying averages 20.34 queries per record and matches 40 of 40 dense-predicted exit indices, including one dense false positive. Its measured-exit MAE is 11.205 samples on the 39 events detected by all seven query paths. The archived fit-plus-inference times are 41.21 s for exit-guided batch querying, 54.21 s for bisection and 127.63 s for dense querying. Recomputing these timings uses the recorded trials. Use the CUDA path below to obtain new timings.

## Within-fold comparisons of plateau length (Section 3.2)

After the Table 3 commands above, run the following from the repository root. This step uses the archived predictions and requires no GPU.

```sh
python -m forecast.within_fold
```

The script reads `work/summary/record_metrics.csv`. It pairs sweeps only within the same validation fold so both forecasts use the same fitted predictor. Of the 40 dense exits, 39 are measured events detected by all seven strategies. The dense false positive has no measured exit and is excluded. The five folds contribute 45, 28, 45, 28 and 3 pairs. Sweeps recur across pairs, so the comparisons are descriptive.

- `work/summary/within_fold_pairs.csv` lists the 149 pairs. Each gap is the first sweep's remaining plateau length minus the second's in samples, ordered by record ID. Subtracting 351 from both exit indices leaves the gap unchanged.
- `work/summary/within_fold_summary.csv` gives pooled within-fold counts and results for each fold. The reference is either dense predictions (`C`) or measurements (`Measured`). A matching order requires equal signs, including zero for a tie.

Relative to dense querying, linear interpolation (`B`) changes 116 gaps by one to four samples. It preserves the strict order in 111 of those pairs, creates three ties and breaks two ties, with no reversals. Exit-guided refinement (`Exit`) preserves all 149 dense gaps. Against measurement, the number of matching orders or ties rises from 102 to 104 and the mean absolute gap error falls from 15.70 to 15.56 samples.

## Run the live CUDA benchmark

The recorded run used Python 3.12.7, PyTorch 2.11.0+cu128 and TabPFN 2.0.9 on an NVIDIA GeForce RTX 5070 Ti Laptop GPU. Install a CUDA-enabled PyTorch build that matches your hardware. These commands use CUDA 12.8 and install the archived TabPFN source revision via Git.

```sh
python -m pip install torch==2.11.0 --index-url https://download.pytorch.org/whl/cu128
python -m pip install -r requirements-cuda.txt
```

Download the [official regression checkpoint at the frozen revision](https://huggingface.co/Prior-Labs/TabPFN-v2-reg/blob/4972a65a1b30806315c6f92499959ffbfc69a673/tabpfn-v2-regressor.ckpt) and place it at the repository root or pass its local path to `--weights`. The runner verifies its SHA-256 as `2ab5a07d5c41dfe6db9aa7ae106fc6de898326c2765be66505a07e2868c10736`.

```sh
python -m forecast.run_cuda --weights tabpfn-v2-regressor.ckpt
python -m forecast.recompute --live work/live --output work/live-summary
```

Add `--fold fold0` for a one-fold check. A complete scoring run needs all five fold outputs. Each fold checks the archived feature and label hashes, fits one context, warms all seven paths, then times each path three times in rotating order with CUDA synchronization. Existing sealed fold outputs are checked before reuse. Saved predictions are generated from the training curves, observed prefixes and training-derived voltage program. Measured evaluation targets are loaded by the separate scoring command.

## Repository contents

- `forecast/rules.py` defines the exit and bracket rules.
- `forecast/kernels.py` builds model inputs and queries the anchor and refinement positions.
- `forecast/paths.py` implements the remaining P70 controls and records query calls.
- `forecast/prepare_data.py`, `forecast/run_cuda.py` and `forecast/recompute.py` implement the three reproduction steps.
- `protocol.json` and `evidence/` contain the fixed experiment settings and the P70 reference outputs. `B`, `Exit`, `Start`, `Bisection`, `C`, `Uniform` and `Spread` identify the seven query paths.

## Figures 4 and 5, Table 4 and the reconstruction check

After preparing the Zenodo data above, run these commands from the repository root.

```sh
python extensions/verify.py
Rscript --vanilla extensions/Fig4/Source/draw_Fig4.R
Rscript --vanilla extensions/Fig5/Source/draw_Fig5.R
```

The Python command needs the same NumPy and pandas installation as the main comparison. It reads the prepared measurements in `work/data`, checks the stored predictions and timing trials, and writes recomputed CSVs to `work/extensions`. The check includes the 28 measured exits detected by all three dense predictors in the first three rows of Table 4. The two R commands can be run independently on the supplied plot CSVs. Install grid, jsonlite, ragg and svglite and use an R build with Cairo support and Arial available. Each script writes PDF and 600 dpi PNG files to the corresponding figure folder.

- `extensions/predictions.npz` contains current forecasts in μA and query masks ordered by sweep ID and sample 351–500. For the separate 150-label XGBoost benchmark, `xgb150.csv` supplies per-sweep scores and exit indices. The other CPU comparisons use 16 labels.
- `batch_trials.csv` and `batch_calls.csv` describe the batch-limit experiment. The extended benchmarks use `extended_trials.csv` in seconds. The single-thread comparisons use `cpu_trials.csv` and `cpu_setup.csv` in milliseconds. Timings are summed fold medians, adding one fit and any recorded setup per fold for total time. Compare times only within a run.
- `reconstruction.csv` compares the original curves with linear reconnection through all queried outputs in Section 3.2. The alternative reconstruction has no new timing measurements.

The extensions reproduce results from archived outputs. The live CUDA path above covers the seven P70 strategies. The original filenames `table2.csv` and `s3c_paired.csv` are retained for compatibility with earlier manuscript versions. They describe the seven-strategy comparison now in Table 3 and its paired statistics.

## Sources

- Kim, S.-Y., Rivera-Sierra, G., Shiferaw Mengesha, B., Iñiguez, B., and Bisquert, J. Electroforming measurement dataset, version 2. [Zenodo 17799630](https://doi.org/10.5281/zenodo.17799630).
- Hollmann, N. et al. Accurate predictions on small data with a tabular foundation model. *Nature* 637, 319–326. [Article](https://doi.org/10.1038/s41586-024-08328-6).
- The [pinned TabPFN source](https://github.com/PriorLabs/TabPFN/tree/9b8f498fef327548c51c17edb747f705fc7dcaac) and [checkpoint license](https://huggingface.co/Prior-Labs/TabPFN-v2-reg/blob/4972a65a1b30806315c6f92499959ffbfc69a673/LICENSE.txt) are maintained upstream.
