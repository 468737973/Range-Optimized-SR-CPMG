# Range-optimized SR-CPMG: data and MATLAB code

This repository accompanies the manuscript *Rapid Site-Resolved T₁ and T₂ Measurements in Natural-Abundance ¹³C NMR Using Range-Optimized SR-CPMG*. It contains the Bruker TopSpin data for the three ¹³C samples, scripts for the experimental fits and Monte Carlo simulations, and the saved results used to check reproduction.

## Requirements

- MATLAB R2024b, the version used for the manuscript analysis.
- Optimization Toolbox for `lsqcurvefit` in the experimental and Monte Carlo scripts.
- Global Optimization Toolbox for `ga` if rerunning `CRLB.m`.
- Parallel Computing Toolbox is optional. `MonteCarlo.m` can run serially with `use_parallel = false`. For serial optimization in `CRLB.m`, set `'UseParallel', false` in the GA options.

Keep the directory structure intact and open this directory as the MATLAB current folder. The experimental scripts locate their inputs relative to the script files. A writable copy of the repository is needed to save outputs.

## Reproduce the experimental results

Run the following commands in MATLAB:

```matlab
run('T1_T2_traditon.m')
run('experiment.m')
```

Both scripts default to processing all three samples using saved phases, without interactive phase adjustment. They fit the original data again and write to new output directories.

| Script | Inputs and what is fitted | Where to check the results |
| --- | --- | --- |
| `T1_T2_traditon.m` | Reprocesses the independent IR and CPMG datasets using the fixed phases in [Traditional_reference_phases.csv](Traditional_reference_phases.csv). These fits give the reference T₁ and T₂ values in Table 1. | `Traditional_Replay/<timestamp>/traditional_replay_summary.csv` reports the new fit, differences from the saved fit and reference value, and whether the new fit matches the precision displayed in the manuscript. The run also saves individual fits and diagnostic plots. |
| `experiment.m` | Reprocesses the nine SR-CPMG replicates per sample. It loads `ph0`, `ph1`, and `pivot` from `SR_CPMG_Figures/<sample>/SR_CPMG_BCD_data.mat`, then fits T₁ and T₂ jointly. This produces the numerical results in Table 1 and the experimental panels in Figures 3, 4, and S1. | `SR_CPMG_Replay/<timestamp>/<sample>/` contains the replicate-level fit CSV, diagnostic figures, and `replay_comparison.csv`. The `Validation_from_fits/` subdirectory contains summary statistics and the relative-deviation panel. |

Keep both `SR_CPMG_BCD_data.mat` and `SR_CPMG_fitted_params_each_repeat.csv` in each original sample folder. The MAT file provides the phase parameters. The CSV supplies the saved results for comparison after refitting.

The traditional phase table records the fixed candidates selected from the archived phase scan. The saved fit values and manuscript targets are used only for comparison after fitting. To inspect other phases, set `cfg.mode` in `T1_T2_traditon.m` to `'scan'` or `'manual'`. To adjust SR-CPMG phases interactively, set `phaseMode = 'manual'` in `experiment.m`. Set `cfg.samples` or `samples`, respectively, to process a subset.

### TopSpin data layout

The raw experiments are organized under [rawdata_topspin/](rawdata_topspin/). Within each sample, experiment `1` is IR and experiment `2` is CPMG. The remaining numbered directories shown below are SR-CPMG acquisitions. Each pair of consecutive experiment numbers contains the two phase-cycle acquisitions for one SR-CPMG replicate.

| Sample folder | IR recovery times | CPMG echo times | SR-CPMG phase-cycle pairs |
| --- | ---: | ---: | --- |
| `lactate` | 13 | 18 | `5/6` through `21/22` |
| `malate` | 16 | 16 | `29/30` through `45/46` |
| `mixture` | 25 | 18 | `21/22` through `37/38` |

The acquisition parameters, time lists and pulse programs are included with the raw data. The readers in [help/](help/) are added to the MATLAB path automatically by the two experimental scripts.

### Reproduce the time comparison in Table 1

The reference relaxation times are fitted from the actual IR and CPMG datasets listed above. The reported timing comparison uses standardized IR and CPMG schedules of 10 logarithmically spaced points each, with the lower bound of 0.1 s and upper bounds of 5 × T₁,max for IR and 5 × T₂,max for CPMG. Round the times to the nearest millisecond. Each reference point uses two scans in this estimate. The modeled time per scan is 5 × T₁,max plus the IR recovery time or CPMG echo time, plus 1 s for acquisition. The sample-specific design limits (T₁,max, T₂,max) are (13, 6.5) s for sodium lactate, (5, 4) s for malic acid, and (15, 7.5) s for the mixture.

For SR-CPMG, use each sample's `Complete_sampling_schedule.csv` under `SR_CPMG_Figures/<sample>/`. Add the recovery delay, echo time, and 1 s acquisition for each of the 10 points and multiply the sum by two for the two phase-cycle steps. The time comparison excludes the initial wait before each SR-CPMG acquisition block and other fixed overheads.

## Reproduce the simulations and figures

| Script or directory | Purpose |
| --- | --- |
| [figure1.m](figure1.m) | Generates Figure 1(b–d) in `Fig1_Output/`. The spectra and fitted curves in panels (c) and (d) are illustrative. |
| [MonteCarlo.m](MonteCarlo.m) | Runs the Monte Carlo comparison for the 169 ground-truth combinations with 2,000 trials per combination and a fixed random seed. It generates Figure 2 and Figures S2–S4 using the implemented schedules in the script. |
| [MC_Figures/](MC_Figures/) and [MC_Supplement_Figures_Replot/](MC_Supplement_Figures_Replot/) | Contain the saved simulation figures and plotting data. See `Figure2_paper_data.mat` and `S2_data.mat` through `S4_data.mat` for the numerical maps. |
| [CRLB.m](CRLB.m) | Reruns the range-based optimization using a genetic algorithm. Use the bundled schedules to reproduce the figures. Rerunning the optimizer may produce a different schedule. |

`MonteCarlo.m` reuses a compatible `Monte_Carlo_results.mat` cache when one is available and creates one under `MC_Results/` after a successful run. The repository includes the saved maps and figures. A full simulation cache is currently absent. A fresh run can therefore take substantial time. The script writes figures to `MC_Figures/` and `MC_Supplement_Figures_Replot/` under the MATLAB current folder. Run it in a writable copy if you want to retain the supplied exports.

## Coverage

This repository provides source data and scripts for the ¹³C experimental results, the sequence illustration, and the Monte Carlo analysis. The raw ¹H PROJECT data and processing script for Figure 5 are outside the scope of this package.
