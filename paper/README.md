# Scripts of the PHASE paper

MATLAB scripts that reproduce the validation results of

> R. Monti et al., *PHASE: an integrated software framework for PSI processing
> and spatio-temporal displacement modeling*, submitted to Computers &
> Geosciences.

They call the PHASE modeling code in `../matlab/science` and are not part of
the application: the installers and the in-app updater ignore this folder.

| Result in the paper | Script | Input |
| --- | --- | --- |
| Section 4.2, temporal modeling benchmark: RMS error table, 2σ coverage, settlement and non-stationary seasonal figures | `reproduce_benchmark.m` | none (synthetic data) |
| Section 4.5, spatial cross-validation table | `crossvalidate_spatiotemporal.m` | `modelInputs.mat` of a PHASE run |

`reproduce_benchmark` runs `benchmark_temporal_synthetic` and
`plot_benchmark_temporal`; both can also be called on their own (see `help`).

## Requirements

- PHASE v7.3.0 or later (this folder of the same release). The benchmark
  depends on the temporal model of v7.3.0, which rejects Fourier periods
  longer than `max_period_days`; earlier versions give a different settlement
  row in the RMS table.
- MATLAB with the Mapping, Statistics and Machine Learning, and Signal
  Processing toolboxes (the results in the paper were computed with R2026a).
- The geoSplinter executable of your platform in `../bin/geoSplinter/`
  (included in the repository).

## Synthetic temporal benchmark

From the PHASE folder in MATLAB:

```matlab
addpath paper
reproduce_benchmark('benchmark_results')
```

This takes about 8 minutes on an Apple M-series Mac. `benchmark_results/benchmark_temporal_summary.csv`
contains, for each scenario, the mean and standard deviation over the 50
realizations of the RMS error of the linear, linear + annual and PHASE models
(the RMS table of Section 4.2) and of the 2σ coverage. `figure_9*.png` and
`figure_10*.png` are the panels of the settlement and non-stationary seasonal
figures. `benchmark_temporal_rms.csv` lists every realization.

The noise is generated with `rng(42)`; with MATLAB R2026a on macOS the run
gives exactly the values and figures of the paper. Other options (number of realizations, noise level, calendar) are
listed in `help benchmark_temporal_synthetic`.

## Spatial cross-validation

The cross-validation reruns a spatio-temporal model with some PS withheld.
Its input is the `files/modelInputs.mat` that Displacement Modeling saves in
the run folder after an automatic spatio-temporal run. The H4 highway and dam
PS were obtained from Sentinel-1 data, which are open (Copernicus Data Space
Ecosystem, ASF), with PHASE Modules 1a and 1b; the PS datasets themselves are
not distributed.

```matlab
addpath paper
in = '<run folder>/files/modelInputs.mat';
% H4 highway (1D): LSC and splines, leave-one-out and 500 m blocks
crossvalidate_spatiotemporal(in, 'cv_h4_stc_loo',   'engine', 'STC1D');
crossvalidate_spatiotemporal(in, 'cv_h4_det_loo',   'engine', 'DET1D');
crossvalidate_spatiotemporal(in, 'cv_h4_stc_block', 'engine', 'STC1D', 'scheme', 'block', 'blockLength', 500);
crossvalidate_spatiotemporal(in, 'cv_h4_det_block', 'engine', 'DET1D', 'scheme', 'block', 'blockLength', 500);
% dam (2D): same with 'STC2D' and 'DET2D', leave-one-out
```

Each run writes `crossvalidation_summary.csv`; the columns `rms_e_c_mm`,
`std_z_c` and `pct_abs_z_c_lt_2` are the three columns of the table in
Section 4.5.
Leave-one-out needs one model run per PS and can take hours; finished folds
are saved in `folds/`, so an interrupted run resumes where it stopped.
`'maxFolds', 5` gives a quick check.

### Checkpoint identity

Completed folds are reused only when the input file SHA-256, effective engine,
fold settings, scientific source/runtime fingerprint and withheld indices agree.
Checkpoints from versions without this identity are recomputed. Changing output
paths or increasing `maxFolds` does not itself invalidate matching folds.
New STC1D input captures record and use the 1D covariance choices; old captures
that only recorded 2D fields reproduce those historical choices with a warning.
