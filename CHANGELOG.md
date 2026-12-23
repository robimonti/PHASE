# Changelog

## v7.6.6 — unreleased

- **Terrain risk on islands and coasts.** The PSI suitability map no longer skips the layover/shadow screening with "the orbit does not match the exported grid" when the AOI contains sea. SNAP geocodes sea pixels at zero height, but their exported elevation can be interpolated from the coast; the check now accepts either height. It still rejects a shifted radar grid.

## v7.6.5 — 2026-12-23

- **Spatial covariance step.** With the automatic setting, the distance step of the empirical spatial covariance in the 2D spatio-temporal model was computed from the map coordinates instead of the distances between points: over a small area it was thousands of kilometres, so all the pairs fell in one bin and the spatial correlation length was not estimated. The step now follows the spacing and the extent of the points. When a covariance curve has too few bins for the full fit, PHASE fits the kernel to the available bins instead of using a fixed decay. Displacements change little; **standard deviations of 2D collocation (STC) models with the automatic step change**. Models with a manual step, 1D models and custom models are not affected by the step error.
- **Exact and faster collocation.** The automatic STC models (1D and 2D) solve the covariance system through its separate time and space factors. The result is the same as with the full matrix (differences below 0.001 mm), but memory no longer grows with the square of the observations. Custom models still use the full matrix. Set `PHASE_STC_SOLVER=dense` to use the full matrix in the automatic models too.
- **Update stack.** A new page in Preprocessing guides the update of a processed Sentinel-1 stack: current stack, new images with the reason why an image cannot be used, settings fixed by the stack, settings that can change, products that are recomputed, and the next steps in StaMPS and Modeling. The update always uses the DEMs, polarisation, AOI and optional products of the stack. It replaces the "Update an existing processed stack" switch. PHASE can restore a stack after an interrupted update and finish a run that failed in its last steps. Start preprocessing asks for confirmation before it replaces a processed stack.
- **LIA in stack updates.** Updating a stack with local incidence angle rasters no longer stops with `PHASE:MissingRasterBand`.
- **Remaining time.** Preprocessing estimates the remaining time from the measured duration of each step, and from earlier runs on the same computer, and shows it as a range.
- **SNAP errors.** Subswaths outside the AOI are skipped and reported as not needed. Failed products are listed at the end of the step with the cause and what to do, and the run stops there instead of continuing with an incomplete stack.
- **DEM-error-only export (v-d).** PHASE StaMPS can export displacement time series with only the DEM error removed, keeping orbit ramps and atmosphere. StaMPS subtracts the master phase twice in these series, which adds a jump at the master date; PHASE removes the second subtraction. Velocities are unchanged.
- **Single-image downloads.** Downloading or retrying exactly one image no longer stops with "The download manifest contains no files." A satellite map request for a single tile had the same problem and is fixed too.
- **Two adjacent Sentinel-1 frames.** When the AOI spans two consecutive frames, select both on every date in the ASF results: PHASE downloads them together and joins them before the split, for the master and for the slaves. The run used to stop because the SNAP graphs for this step were missing, and the two master images were kept apart. The update search looks for both frames. Frames that are not consecutive, incomplete dates and more than two ZIPs per date are refused with the reason.

## v7.6.4 — 2026-12-22

- **Temporal collocation threshold.** The default minimum signal-to-noise ratio for collocation in the temporal model is 0.10 again. Since 2026-07-31 it was 100.10, so the collocation stage almost never ran with the automatic setting. Temporal results can change for PS whose spline residuals still contain a correlated signal; projects with a manual threshold keep their value. Spatio-temporal models are not affected.
- **Citation metadata.** `CITATION.cff` lists the authors, ORCIDs and title used by Zenodo and GitHub.

## v7.6.3 — 2026-12-21

- **Update restart on Windows.** Updating with no project open no longer fails with "argument --project: expected one argument". The option is now sent only when a project is open.
- **README.** The DOI badge points to the Zenodo record of all versions instead of v4.0.1.

## v7.6.2 — 2026-12-18

- **Multi-track projects.** The hub follows the active track from the SNAP stack to its PSI dataset and latest displacement export. The run monitor offers a button to move to the next module. Model inputs with calendar dates set the reference date automatically.
- **AOI and grid.** Preprocessing can copy the bounds of another project or track. Modeling preserves drawn polygons, records the effective AOI with each output, checks imported coverage and reports differences when combining models.
- **Geometry and uncertainty.** Dataset names use SNAP's PASS attribute. Terrain-screening diagnostics identify the product and radar-grid offset. Combine accepts spatial DET and STC models and prompts for the antenna look side when needed. Small native STC output grids reuse the whitened targets already computed by the engine.
- **Model settings and results.** Parameter information buttons explain the controls. The final settings page can start the run. Results include animated GIFs when enabled.
- **Combination checks.** Select labeled model rows, inspect incompatibility reasons and compare reference areas. Short common periods warn about velocity reliability. Standard-deviation sidecars document conditional uncertainty.

## v7.6.1 — 2026-12-17

- Update restart: the worker's Python runs isolated (`-I`) and without the
  `PYTHON*` variables a MATLAB session may carry, and only its JSON reply is
  read, so start-up messages no longer break the handshake. When the
  automatic restart still cannot be prepared, PHASE offers to close MATLAB:
  the downloaded update is installed the next time PHASE starts. The error
  now quotes what the worker printed. Interpreter discovery is isolated too.
- SNAP memory guard: on machines with more than 16 GiB of RAM it only caps
  the tile cache (`-c`) at 70 % of the GPT heap, as SNAP recommends, and the
  threads (`-q`) at the number of cores; it no longer adds `-x`. Smaller
  machines keep the conservative guard. `PHASE_SNAP_MEMORY_GUARD=off`
  disables it. Each change is logged with its reason.
- Preprocessing: clearer SAR tracks. The top bar shows the active track
  (a selector only with two or more), "+ Add track" opens a dialog that
  explains what a track is and the three steps that follow, and a new,
  empty track shows what to do next until its images arrive.

## v7.6.0 — 2026-12-17

- Line-of-sight geometry in the exports, the first step towards combining
  ascending and descending datasets:
  - StaMPS PSI writes `<export>_geometry.csv` next to each displacement
    export: incidence angle (from the ellipsoid vertical, as StaMPS computes
    it for SNAP data) and heading of every PS, and the unit vector from the
    ground to the satellite. `_series.json` adds a `geometry` summary: orbit
    direction, heading, incidence range, sign convention (positive towards
    the satellite). The displacement CSV/XLSX are unchanged, and a missing
    geometry never stops the export. Re-referenced and unwrap-corrected
    exports keep the geometry of their source.
  - Displacement Modeling carries the geometry to its results:
    `files/<name>_los_geometry.csv` (every output point: PS, grid or
    centerline nodes), the `IncAngle`, `Heading`, `LOS_E`, `LOS_N` and
    `LOS_U` fields of the shapefile and `PHASEresults.mat`, an
    `_incidence.tif` beside the 2D GeoTIFFs and a "Line-of-sight geometry"
    block in the General sheet. Exports of earlier versions take the geometry
    from their StaMPS folder, when it still exists. At grid and centerline
    nodes the incidence comes from a plane fitted to the PS (about 0.001°
    from the StaMPS values on the test dataset).
- Displacement Modeling: new "Combine geometries" page (Tools). It combines
  model results of the same area seen from different orbits or sensors into
  east-west and vertical displacement, and north too when the geometries
  can resolve it (at least one left-looking acquisition): weighted least
  squares node by node and epoch by epoch, with weights from the model
  standard deviations, on regular epochs over the common period. Checks run
  before combining: same projection and nodes (or interpolation onto the
  first model's grid, with a warning), common period, distinct geometries,
  same reference area. With north assumed zero, the record states how much
  real north motion would appear in east and up. Results go to
  `DISPLACEMENT_MODELS/combined_NNN` as series PHASE Model can read
  (`combined_east`, `combined_up`, `combined_north`, with standard
  deviations), GeoTIFFs for 2D grids, a quality table and `combination.json`.
- PSI exports (CSV and XLSX, also the wrapped-phase `_phW` export, derived
  exports and combined series) name their columns: row 1 is `point, lon,
  lat, velocity_mm_per_year` followed by the date of each epoch
  (`yyyy-MM-dd`), instead of `Var1…Var4, table_p2_1…`; row 2 keeps the
  epochs in days. The layout read by PHASE Model is unchanged.
- Displacement Modeling names the modelled quantity in figures, colour bars
  and the Excel report from the export metadata: a vertical, east-west or
  north-south series made by "Combine geometries" is labelled as such
  instead of "LOS displacement".
  Combined series are on evenly spaced epochs (the last days of the common
  period after the last step are left out), as the temporal model needs.
  Their CSV/XLSX series hold only the nodes the combination resolved; the
  GeoTIFFs keep the whole grid.
- Wrapped phase export (`ph_output = wrapped`, `<export>_phW`) corrected:
  - the master acquisition is now 0. StaMPS Step 5 subtracts the per-PS
    master contribution from every column, the master's own included, so
    the master column held a meaningless phase (about 0.6 rad RMS on the
    test dataset);
  - the phase is referenced like the displacement export: the phase of the
    complex mean of the reference PS (`ref_centre_lonlat`, `ref_radius`, via
    StaMPS `ps_setref`) is subtracted from each acquisition. Before, a
    phase common to the whole scene stayed in every interferogram;
  - `_phW.json` gives the quantity, master date, reference, PS counts,
    sign convention (displacement = −phase·λ/4π, positive towards the
    satellite) and wavelength. The point numbers are those of the
    displacement export, also when a circle is selected.
  The centre and radius fields only choose which PS are written: they are
  now labelled "Wrapped export centre/radius", with help text, instead of
  "Wrapped reference …". PHASE Model refuses a `_phW` file with a clear
  message instead of reading its first phase column as a velocity. On the
  test dataset the exported phase agrees with the referenced StaMPS
  unwrapped phase, rewrapped, within 0.1 rad (median) except at the
  noisiest epoch.
- Atmospheric assessment export: `acquisition_metrics.csv` gives the date
  (`yyyy-MM-dd`) instead of a MATLAB date number, and
  `deformation_sensitivity.csv` starts with the PS number of the
  displacement export. The values are unchanged (checked against StaMPS on
  the test dataset: the removed component is 0 at the master and has zero
  mean over the reference PS).
- Displacement Modeling writes `files/mat/modelSeries.mat` with every run:
  output points, epochs, modelled displacement, standard deviation,
  geometry and projection, the input of the combination.
- Displacement Modeling: "Use the AOI and grid of another project" copies
  the AOI, the 1D/2D choice and the grid and centerline resolutions of
  another PHASE project, so that the two models have the same nodes. A
  shapefile AOI is copied into this project's AOI folder.
- Projects can hold several SAR tracks (orbits or sensors) of the same
  area. Preprocessing has a track menu and "Add track…": each track has its
  own image stack and settings in `PREPROCESSING/TRACK_<id>`, and the new
  track starts from the settings of the current one. In an existing
  project the stack already there becomes the first track in place (no
  file is moved) and its StaMPS datasets are marked as belonging to it.
  StaMPS datasets are named `<orbit>_<track>_<first>_<last>`, store their
  track in `phase_track.json`, and read the SNAP export and the acquisition
  times (for ERA5) of their own track, also when two tracks share the
  master date. StaMPS datasets, exports and models of every track stay in
  the project, so "Combine geometries" finds them together. The hub shows
  the number of tracks. Projects without tracks work as before.
- Descending StaMPS datasets are now named `DSC_<first>_<last>` (they were
  `DES_…`); existing `DES_` folders, and `DESC_`, are still recognised. The
  PS map of Displacement Modeling takes the orbit from the export's
  geometry, so descending datasets are no longer drawn as "no orbit".
- Review fixes before release:
  - Full conditional covariance propagation for Automatic/Custom DET/STC,
    1D/2D: model runs export predictionCovariance.mat with the coefficient
    or collocation factors of the existing estimator. Combine geometries
    applies the actual spatial/time interpolation and reference subtraction
    to the joint covariance, retaining cross-node/cross-epoch terms. The
    first epoch is exactly 0 ± 0; velocity errors use the full temporal
    covariance. Different acquisition datasets are assumed independent.
    Earlier model runs without covariance factors must be rerun before
    combining. No conservative marginal-variance approximation is used.
  - Unknown antenna side blocks combination until the user explicitly
    confirms Right-looking or Left-looking for that model; the choice is
    recorded. Verified SNAP antenna_pointing remains automatic.
  - Combine geometries requires a verified common reference area: models
    with different reference areas, or with the whole processed area or an
    unknown reference, are refused unless "Combine although the reference
    areas differ" is ticked (then a warning is recorded).
  - The reported leakage of north motion into east and up uses the weights
    of the estimate (it assumed equal weights, which differs with three or
    more geometries); `northLeakageByEpoch` gives it at every epoch.
  - Left-looking acquisitions: the look side is read from the SNAP
    metadata (`antenna_pointing`), written in the export geometry and read
    back, and used for the line-of-sight vectors of Displacement Modeling.
    Before, every export was taken as right-looking. Sentinel-1 is not
    affected.
  - Changing or adding a track saves edits that only the page knew about;
    they could be lost before.
  - A new track starts with master preparation enabled, also when the
    current track was resumed from a later step.
- Version labels, installers and release notes set to 7.6.0.

## v7.5.2 — 2026-12-17

- Successful update checks and staged downloads now show a success icon.
- Added Restart and install / Later after a verified download, and access to
  the same choices when an update is already pending.
- Restart explicitly warns that this MATLAB session, its workspace and its
  other windows will close. No restart happens without the user's choice.
- Before quitting, each live module supplies its latest HTML form values and
  confirms edited settings were saved. Invalid settings or missing replies
  leave MATLAB open; active processing, downloads and atmospheric jobs block
  restart.
- A detached worker waits for the MATLAB PID to exit, applies the staged
  engine transactionally and starts the installed launcher. PHASE reopens
  the same project and reports the installed version. A cancelled MATLAB exit
  leaves the staged update untouched; the worker never kills a process.
- Failed applies preserve their staging under failed-updates and reopen the
  previous engine when available. Restart logs remain outside engine/.
- Serialized launcher/update operations with OS-released locks to prevent
  concurrent engine replacement.
- Updated manual instructions and all application/installer labels to 7.5.2.

## v7.5.1 — 2026-12-16

- Fixed the version shown on Windows: the installer wrote `install.json`
  with a UTF-8 byte order mark, which MATLAB could not read, so the interface
  showed "v7.5.0 dev". PHASE now reads such files, and the installer writes
  them without the mark.
- The installers share one name pattern on every system:
  `PHASE-Installer-<version>-windows-x64.exe`,
  `PHASE-Installer-<version>-macos-arm64.dmg` and
  `PHASE-Installer-<version>-linux-x86_64.AppImage`.
- Opening Preprocessing, StaMPS PSI or Displacement Modeling shows a progress
  dialog until the module page is ready; the chosen section is highlighted at
  once.
- Start saves the visible configuration in every module. Preprocessing and
  Displacement Modeling no longer require Save before Start, as StaMPS PSI
  already did; the saved file and the validation are unchanged.
- StaMPS PSI: each processing parameter has an "i" button. Hover or focus
  shows what the parameter does, what raising or lowering it (or each
  option) changes in the result, typical uses and the PHASE and StaMPS
  defaults, based on the StaMPS 4.1 manual and code; a click keeps it open.
- StaMPS PSI: removed `unwrap_alpha` and `unwrap_hold_good_values`. StaMPS
  4.1 never reads the first, and reads the second only in small baseline
  processing, which PHASE does not use; results are unchanged. Saved
  configurations that contain them still load.
- StaMPS PSI: the yes/no parameters are switches. The configuration and
  StaMPS still receive `y` or `n`.
- Numbers and dates no longer follow the system locale: decimals always use a
  point (e.g. the weeding standard deviation showed "1,00"), and dates are
  written YYYY-MM-DD, with a calendar button for the system picker.

## v7.5.0 — 2026-12-16

- Changed the TRAIN processing sequence: every run with tropospheric
  correction now unwraps first without correction (Step 6 with
  `subtr_tropo = n`), prepares the correction, then runs Step 7 and Steps 6
  to the last step as configured. Unwrapping, SCLA, SCN and `tca` files of
  earlier runs are deleted before the first unwrapping, so reruns may differ
  slightly from v7.4.
- Added separate linear estimation and independent evaluation polygons, with
  map and time-series inspection and an explicit assessment export.
- Added an optional controlled comparison (off by default): Step 5 inputs are
  saved before unwrapping and an isolated correction-off StaMPS branch can be
  built on demand.
- Added per-acquisition evaluation metrics: dispersion, correlation and slope
  with height (mm/km), removed RMS; per-PS velocity and annual-amplitude
  changes as sensitivity indicators.
- Added the optional ERA5 provider (CDS / PyAPS) with hourly interpolation,
  per-PS incidence, a verified NetCDF cache, parallel CDS requests and
  acquisition-time provenance. Its Python packages are installed on first use,
  not by the installers or the updater. ERA5 errors name the cause (e.g. the
  dataset licence not accepted) without echoing CDS messages.
- Added a guided ERA5 access card (CDS API key): the key is checked with CDS
  before it is saved in the user profile, and the first-time installation of
  the ERA5 Python packages and the CDS check are shown as live stages with
  elapsed time and the latest pip line, followed by a clear outcome. Keys are
  passed to Python over stdin and are never saved in project configuration,
  exports, logs or command arguments.
- Installers: the Windows installer now shows the PHASE logo (a small
  installer logo is embedded and decoded without its colour profile, with a
  text mark if it cannot be read); the macOS and Windows installers follow the
  app's design (colours, type, buttons, fields, sidebar steps); the Linux
  dialogs carry the PHASE icon; both authors are credited.
- Removed the ERA5 cache folder option: verified ERA5 files are always cached
  per user (`prefdir/PHASE/era5`), outside projects. Older configurations that
  still contain the option load unchanged.
- Redesigned the interface on a shared design system: run monitor with stages,
  project home with recent projects and AOI thumbnails, module lockups, filled
  form fields, TS Points as a page (series of the listed points with their
  mean and spread, rate per point, undo, chart cursor), rate histograms under
  the TS Points and Reference area maps, and a figure gallery of PHASE Model
  results.
- Fixed the inverted stable-area exclusion mask in the pinned TRAIN linear
  estimator; retained the original least-squares model and an original-source
  backup.
- Updated the English user manual to v7.5.0 with current hub/module screenshots,
  guided ERA5 setup, controlled atmospheric assessment and HTML TS Points.
- Aligned application and Windows/macOS/Linux installer version labels with v7.5.0.

## v7.4.1 — 2026-12-15

- Route the 1D covariance choices to STC1D Automatic and Custom, and retain
  those choices in modelInputs. Old captures reproduce their recorded choices.
- Bind GUI unwrapping corrections to the exact displayed detection, source
  series and settings; changing controls invalidates the selection.
- Bind cross-validation checkpoints to input bytes, effective engine, fold
  settings and scientific code/runtime fingerprints; old or mismatched folds
  are recomputed. Increasing maxFolds can reuse matching completed folds.
- Propagate Automatic STC background uncertainty using its actual fit weights
  and the final collocation covariance, including nuisance terms and temporal
  re-referencing. Displacement predictions and outlier selection are unchanged.
- Restrict Gaussian-times-cosine covariance to time and 1D space. Existing
  2D spatial cosine settings require an explicit Gaussian/Exponential choice.

## v7.4.0 — 2026-12-09

- PHASE StaMPS, new **Reference area** page: refer the exported displacements
  and velocities to another area without running StaMPS again
  (`phase_stamps.rereference`, the same mean subtraction StaMPS applies). The
  map shows the PS velocities; click to centre the new circle. The page
  previews the area (PS count, velocity dispersion with a warning above
  1 mm/year, velocity shift, annual amplitude and mean series of the area),
  can exclude reference PS with anomalous velocity, and suggests stable areas
  (`phase_stamps.referenceCandidates`) with the spread they imply. The result
  is a new export `<name>_refNN` (XLSX, CSV and `_series.json` with the area
  and the mean reference series); the original export is never changed.
- PHASE StaMPS, new **Unwrapping check** page: finds jumps of whole half
  wavelengths shared by neighbouring PS (`phase_stamps.detectUnwrapJumps`):
  a wrong single epoch (corrected by default), a step with an abrupt edge or
  an untestable edge (corrected only if ticked), or a step that fades out
  (likely real movement, never corrected). The corrected export
  `<name>_unwNN` keeps the original untouched and lists every correction in
  its `_series.json` (`phase_stamps.correctUnwrapJumps`,
  `createUnwrapCorrectedExport`).
- Both pages work on any displacement export of the run, including derived
  ones (`phase_stamps.listSeriesExports`), so a corrected export can then be
  re-referenced. Derived exports share `phase_stamps.writeDerivedExport`.
- The series metadata (`_series.json`) records the time origin and the radar
  wavelength (`phase_stamps.seriesMetadata`, `exportHalfWavelength`).
- PHASE Model shows the reference area of a re-referenced export
  (`phase_model.exportReference`) instead of the StaMPS one.
- The export tools read exports with `phase_project.readSeriesExport`, the
  same reader as PHASE Model.

Fixes and maintenance (prepared as 7.3.1, released with 7.4.0):

- Projects must live outside the PHASE installation. `PHASE_Preprocessing`
  and `PHASE_Model` opened without a project ask for one (folder picker;
  error `PHASE:ProjectRequired` without a desktop) instead of writing into
  the installation; `phase_project.create`, `phase_project.chooseProject`
  and `PHASE_StaMPS` refuse a folder inside it
  (`phase_project.isInsideInstallation`).
- Fix: PHASE Model could not read the CSV export of PHASE StaMPS (only the
  XLSX worked): it parsed the comma-delimited file with a comma decimal
  separator and the automatic header detection of `readmatrix`. Model now
  reads both formats with `phase_project.readSeriesExport` (epoch row and
  PS rows located from the data; CSV with "," or with ";" and decimal
  commas). The export is written by `phase_stamps.writeSeriesExport`
  (unchanged layout); `phase_stamps.seriesExportSelfTest` checks the round
  trip.
- Model science code locates geoSplinter from the installation root
  (`phase_model.projectRoot`) instead of the current folder.
- Windows installer: remove the unused PHASE 6 code (App Designer patch,
  `project.conf.template` writer, `.mat` path files, the unused
  `prepare-windows-runtime.ps1`).
- CI: `.github/workflows/matlab-selftests.yml` runs the MATLAB package
  self-tests on Linux (`.github/scripts/run_phase_selftests.m`).

## v7.3.0 — 2026-12-09

Code reorganization and two fixes in Displacement Modeling. Requires an
installation updated to v7.2.9 or later (older updaters reject the new
folder layout).

- Temporal-only pathway: add a longest Fourier period (`max_period_days`,
  default 548 days, set in Model next to the shortest one). On a series with
  a settlement step the detrending residual peaks at half the series span,
  and the periodicity search kept that period as a harmonic (732 days in 24
  of the 50 settlement realizations of the synthetic benchmark). A period
  that long cannot be separated from the trend and is now left to the
  splines. Annual periods are still found on 2-, 3- and 6-year series.
- 2D models: `_model.tif` and `_uncertainty.tif` were written north-south
  mirrored (the raster reference assumed rows starting from the south);
  they are now north-up.

- New repository layout: `matlab/` (all MATLAB code), `ui/` (interfaces and
  logos), `python/` (snap2stamps, scripts, ASF downloader, helpers), `bin/`
  (geoSplinter), `data/` (Natural Earth). Only `PHASE_Hub.m`,
  `phase_update.py` and the documents stay at the root. `PHASE_Hub` adds
  `matlab/` to the MATLAB path; `phase_project.installationRoot` resolves the
  installation from there.
- Drop the `_beta` suffix: packages `phase_model`, `phase_preprocessing`
  and `phase_stamps`. `PHASE_Model`, `PHASE_Preprocessing` and
  `PHASE_StaMPS` hold the launcher code; the `*_beta` launchers are removed.
  `phase_stamps.App` takes the installation folder instead of a launcher
  folder.
- `MatlabFunctions/` is renamed `matlab/science/`.
- Interfaces are staged by `phase_project.uiRuntime` (hub included): shared
  scripts from `ui/shared`, logos from `ui/images` into `assets/`.
- Tests, design notes, the LaTeX manual source and examples move to the
  private development repository; the public CI checks the layout
  (`.github/scripts/check_layout.py`).
- `paper/`: scripts that reproduce the synthetic temporal benchmark and the
  spatial cross-validation of the PHASE paper (`reproduce_benchmark.m`,
  `crossvalidate_spatiotemporal.m`); not installed.
- README: code layout table.

## v7.2.9 — 2026-12-08

- Updater: an update package lists its required files in
  `phase-release.json` (`requiredFiles`, written by
  `installer/build-update-package.py`); `phase_update.py` checks staged engines
  against that list and falls back to the legacy list for older packages.
  Legacy local files are carried over only into folders the new engine has.
  This lets the next release reorganize the package folders.
- Document every MATLAB function, Python script and JavaScript function; add
  `Documenti/CODE_STYLE.md`.
- Remove the archived PHASE 6 applications, obsolete patch tools and tests,
  the unused ASF download mode, `deg2utm.m`, `f1DEmpCovEst_fast.m` and
  `pythonScripts/downloader_update_images.py`.

## v7.2.8 — 2026-12-01

- Temporal-only pathway: propagate the full covariance of the spline
  coefficients (correlations from the constrained normal matrix, variances
  from geoSplinter) instead of a diagonal one. With the uncertainty referenced
  to the first epoch, the diagonal approximation overestimated it several
  times when collocation was skipped.
- Synthetic temporal benchmark: add the `seasonalVariable` scenario
  (year-to-year amplitude modulation and decelerating settlement) and a
  coverage check of the formal uncertainty; add
  `tools/paper/plot_benchmark_temporal.m` for the paper figures.

## v7.2.7 — 2026-12-01

- Spatio-temporal models (STC, DET; 1D, 2D): the polynomial signal background
  is always estimated first and kept as deformation. With residual planes
  enabled, the orbital ramp and the epoch-wise atmospheric terms are then
  estimated on the basis restricted to what the polynomial cannot describe
  (`estimateBackgroundSigNui`, `stNuisanceBasis`), so a common temporal trend
  is no longer confused with the atmospheric offsets and temporal-trend
  corrections are allowed in both modes. DET now uses the same order (it
  previously fitted the planes first). In STC, the estimation error of both
  background parts is propagated jointly to the uncertainty.
- Export uncertainties referenced to the first output epoch, consistently with
  the displacements: STC/DET 1D/2D propagate the covariance with the first
  epoch (zero uncertainty there by construction); the temporal-only pathway now
  references both displacement and uncertainty to the first epoch (previously
  the master) and aligns the raw observations in the report accordingly.
- STC keeps the background of the latest LSC iteration also when the two
  iterations have not converged (previously it was discarded).
- Save the inputs of automatic spatio-temporal runs to
  `files/modelInputs.mat` and the estimated noise variance to
  `files/residualDiagnostics/noise_variance.json`.
- Add `tools/paper/benchmark_temporal_synthetic.m` (synthetic temporal
  benchmark against linear and linear-plus-annual baselines) and
  `tools/paper/crossvalidate_spatiotemporal.m` (leave-one-out, k-fold and
  block cross-validation of the spatio-temporal engines with standardized
  errors).
- Extend the native integration self-test to both background modes, checking
  zero displacement and uncertainty at the first output epoch.

## v7.2.6 — 2026-12-01

- Stop COSMO-SkyMed preprocessing before SNAP when the stack mixes orbit
  direction, look side, polarisation or beam (incidence beyond the critical
  wavenumber-shift value). CSK and CSG acquisitions may still be combined.
- Compute CSK perpendicular baselines from the orbit state vectors and the
  Doppler centroid, and rank every acquisition by its expected coherence as
  master (Hooper et al., 2007). Automatic master selection now takes the five
  best-ranked acquisitions and screens rain in the 24 h before acquisition and
  snow depth over the AOI (Open-Meteo archive: ERA5, ERA5-Land), replacing the
  temporal-centre and late-summer rule, which remains as fallback.
- Add a Baselines and weather panel to the CSK master step: baseline plot
  coloured by expected coherence, candidate ranking with weather and a map of
  the weather cells. It is filled automatically during the run, or on demand
  with Show baselines when the master is chosen manually.
- Fix the StaMPS heading fallback when parms.mat holds NaN.
- Update the manual to 7.2.6 with the CSK checks, master selection model and panel.
- Align application and all installer versions.

## v7.2.5 — 2026-11-19

- Enable close zoom through level 23 in all shared HTML map panels, including
  preprocessing/search, PSI area/quality and modeling AOI maps. Retain level-18
  basemap tiles and fit small geographic extents correctly.
- Update the English manual to 7.2.5, retaining its LaTeX style and scientific
  diagrams. Document suitability, CSK ground AOIs/DEM handling, PSI sub-areas,
  radar-grid inspection, Custom models, covariance controls and outputs.
- Publish the rebuilt PDF and editable Overleaf source ZIP with the release;
  align application and all installer versions.

## v7.2.4 — 2026-11-19

- Allow the radar-grid panel to zoom to level 23 while keeping basemap requests
  capped at level 18; preserve the zoom limits of the other map panels.
- Keep intersecting radar cells visible at close zoom even when no cell centre
  lies inside the viewport. Align application and installer versions.

## v7.2.3 — 2026-11-19

- Add a navigable Radar grid & PS panel to PSI, with selection-stage and
  amplitude-dispersion colours, stage filters and point inspection.
- Load existing runs on demand; adapt radar cell detail to the viewport,
  bound displayed candidates and keep complete candidate exports.
- Export PNG/editable FIG maps for the current extent and the full diagnostic
  CSV, using the same native geolocation and selection history as before.
- Remove the former diagnostic toggle and automatic map export from the Export
  configuration; keep map actions in the interactive panel. Reject invalid
  geolocation cells in diagnostic grid curves.

## v7.2.2 — 2026-11-19

- Prepare missing Rasterio/NumPy packages in the actual screening interpreter
  before analysis and validate WGS84 GeoTIFF writing and reading.
- Check dependencies while preparing updates and on the first managed launch
  after an update, including updates applied by older updater versions.
- Verify GeoTIFF support in Windows, macOS and Linux installers, and isolate
  bundled GDAL/PROJ databases from incompatible inherited environment paths.
- Preserve optional screening retries when dependency downloads are unavailable;
  align all application and installer versions.

## v7.2.1 — 2026-11-18

- Resolve the quality-screening master from complete Sentinel-1 and CSK product
  paths, including Windows paths, instead of using a stale saved master date.
- Support existing projects with one unambiguous retained export; refuse
  ambiguous datasets and report the requested master and missing input paths.
- Place larger quality-map buttons below the section title, above the map.
- Align application and installer versions across all three platforms.

## v7.2.0 — 2026-11-18

- Add automatic preliminary PSI suitability screening after preprocessing, with
  stack coverage, normalised amplitude stability, interferogram coherence and
  validated-orbit terrain mapping diagnostics.
- View screening layers in Preprocessing and on the optional PSI area map;
  export WGS84 GeoTIFFs, provenance and PNG/editable FIG overviews.
- Keep missing evidence explicit, detect stale maps and preserve the existing
  StaMPS preparation and scientific selection workflow.
- Align app and installer source versions across macOS, Windows and Linux.

## v7.1.15 — 2026-11-10

- Check CSK crop/AOI provenance before resume and preserve AOI precision.
- Respect declared external DEM NoData; mask invalid full-area PSI geolocation.
- Preserve StaMPS no-PS flags and give explicit empty-network errors.
- Persist failed SNAP output and stop downstream stages; align app/installer versions.

## v7.1.14 — 2026-11-09

- Optional map-defined PSI sub-areas through the native StaMPS preparation mask, with isolated datasets, area provenance and resume guards.
- Always show all StaMPS parameters; remove the advanced-parameter switch.


All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [7.1.16] - 2026-11-12

- Compute CSK radar crops with native SNAP DEM/orbit geometry; mask the registration halo to the exact requested ground AOI in PSI.
- Track terrain-aware provenance, changed DEMs and current product inventories; require rebuilding old CSK crops.

- Normalize external DEM NoData into a cached, verified GeoTIFF without changing source files, grid geometry, valid elevations or scaling. Prefer zero; preserve valid zero elevations with a collision-free integer sentinel when needed. Apply consistently to CSK and Sentinel-1 DEM-consuming stages.
- Prepare Rasterio in new installers and automatically for existing processing interpreters; read/write in bounded strips and verify cached copies.
- Extend the read-only CSK diagnostic collector to package exact SNAP geometry bands, export coordinates, metadata and logs in one ZIP.
- Align development application and installer labels to 7.1.16. Native CSK AOI geometry and NoData normalization address distinct problems.

## [7.1.13] - 2026-11-05
- Correct CSK automatic/manual master orchestration and remove the Sentinel-1-only update guard from the CSK branch.
- Persist early MATLAB and SNAP diagnostics and fail on unsuccessful master subsetting. Add Python and MATLAB orchestration regressions; align all app/installer versions to 7.1.13.

## [7.1.12] - 2026-11-05
- Load certifi roots in the verified TLS context used for updater metadata and asset downloads, preserving system/custom trust and checksum verification.
- Reproduce and fix Python 3.11 macOS certificate failures; add secure-context regressions and align all app/installer versions to 7.1.12.

## [7.1.11] - 2026-11-05
- Prepare and verify Pillow/openpyxl image support in the actual report interpreter, including existing Python installations on all platforms.
- Detect incomplete report formatting without losing modelling data or declaring success. Test all report sheets on Windows Python 3.14; align app and installers to 7.1.11.

## [7.1.9] - 2026-11-04
- Prepare/repair the Windows Triangle runtime independently of system Git, replacing its complete DLL set and checking the real executable operation.
- Exercise production installer helpers in Windows CI for absent, partial and reused runtime caches. Correct misleading failure messages; align all app/installer versions to 7.1.9.

## [7.1.8] - 2026-11-04
- Consolidate the validated custom-model workflow: exclusive expression/function selection, shapefile map preview, clearer coordinate/preview controls, covariance ordering and output sections.
- Replace hub alerts wording with relative anomalies; remove temporary UI actions while preserving the validated scientific calculations.
- Align application and all installers to 7.1.8.

## [7.1.7] - 2026-11-03
- Remove temporary example UI; choose whether to restore the automatic custom residual field, with target-consistent uncertainty and component exports.
- Enable native temporal checks by default, including local PS trends and identifiable time-space interactions; preserve atmospheric-offset semantics.
- Fix degree-three 1D STC observation reconstruction; align app and all installers to 7.1.7.

## [7.1.6] - 2026-11-03
- Simplify custom-model controls and add an estimated temporal quadratic example. Preserve existing advanced profile settings and expose their active status.
- Align app and installers to 7.1.6.

## [7.1.5] - 2026-11-03
- Separate temporal trend selection from spatial prediction validation; refine regularisation among temporally supported mean fields.
- Add independent-noise, oscillatory-signal and valid long-range covariance regression checks.
- Align application and installer versions to 7.1.5.
- Prepare 7.1.4: group covariance controls, consolidate editable figures and automatically validate residual mean fields in custom modelling. Preserve native outlier/covariance estimators and record unsupported fits for review.

## [7.1.3] - 2026-11-03
- Restore native covariance figures and organize custom outputs in files/customModel.
- Add optional residual temporal diagnostics/correction and bounded covariance lengths across automatic/custom DET/STC. Preserve original outlier filtering.
- Propagate the additional custom temporal fit with shared-data cross covariance.
- Autofit numeric report columns, wrap sidebar paths and space the AOI source controls.
- Fix skipped-candidate preallocation in automatic DET2D; align app/installer versions.

## [7.1.2] - 2026-11-02
- Export custom STC empirical covariance/kernel plots as PNG and FIG, with
  contributing pair counts, marginal fits and the actual common-amplitude
  prediction kernel; export residual-mean diagnostic plots for custom DET/STC.
- Recover covariance plots from an existing STC JSON without refitting.
- Enter query-point IDs and WGS84 coordinates in the GUI or load TXT/CSV;
  GUI points are saved to the same TXT format and use the same processing path.
- Export dated custom query series with components and conditional uncertainty;
  fix X/Y query detection and normalise numeric station IDs for report exports.
- Preserve input coordinates/times and query predictions in custom MAT results.
- App and installer labels aligned to 7.1.2; automatic scientific engines and
  outlier rejection remain unchanged.

## [7.1.1] - 2026-11-02
- Simplified Automatic/Custom selection and moved the AOI source choice above
  the map; shapefile mode no longer requires opening the drawing map.
- Custom model time starts at the first acquisition, with no separate offset.
- STC memory budget is expressed in GiB with an explicit matrix-RAM estimate.
- Custom progress distinguishes outlier filtering, model fitting, covariance
  fitting/factorisation and grid/PS/query prediction with uncertainty.
- Equivalent Cholesky-whitened uncertainty equations and larger bounded
  prediction blocks remove repeated dense covariance products. Automatic
  scientific functions and the original outlier filter remain unchanged.
- Clarified that the output temporal step is in days, including predictions
  between acquisitions. Private student input is excluded from Git.
- App/installer development versions aligned to 7.1.1.
- Automatic spatial centering for the normal custom workflow; coordinate
  overrides are grouped in an optional section, expanded for non-defaults.

## [7.1.0] - 2026-10-30
- Optional custom deterministic models for spatio-temporal DET/STC in 1D/2D,
  with fixed or bounded estimated parameters and MATLAB function support.
- Separate custom entry points preserve the automatic scientific engines and
  copy their outlier rejection verbatim.
- Two-stage fitting, explicit shared-data covariance propagation and
  reproducible component/parameter exports. See
  [the custom-model guide](Documenti/PHASE_7_1_CUSTOM_MODELS.md).
- App and installer labels aligned to 7.1.0; custom models released for real-project testing.

### Added
- Unified PHASE 7 hub and one-installation/many-project workflow.
- Apple Silicon installer and tested native StaMPS/TRAIN PSI path.
- Linux AppImage installer with pinned local StaMPS/TRAIN build preparation.
- In-app v7 engine update flow and draft release packaging workflow.
- Sequential four-folder layout for new projects; existing layouts preserved.

### Fixed
- StaMPS Python module resolution on macOS and SNAP memory guards across OSes.
- Incorrect wrapped-phase completion text after an unwrapped export.

## [6.1.1] - 2026-09-28
### Fixed
- Prevented the Windows installer from hanging or leaving orphaned Git
  processes when installing to mapped or UNC network drives.
- Clone repositories locally with bounded subprocesses, then copy them to the
  chosen destination with retry-limited `robocopy`.

## [6.1.0] - 2026-09-17
### Added
- Optional StaMPS radar-grid diagnostic figures for initial amplitude
  dispersion and candidate selection/weeding evolution.
- Candidate-level CSV and JSON provenance export using the original SNAP
  longitude/latitude grids, with an explicit interpolation fallback.
- Multi-patch-safe stage reporting and merge-resampling metadata.

## [6.0.0] - 2026-08-01
### Added
- Native Windows support for StaMPS stage (via [`pyccino/StaMPS`](https://github.com/pyccino/StaMPS) Windows fork), enabling end-to-end PSI processing on Windows 11.
- Automatic discovery of the StaMPS Windows installation via `StaMPS_CONFIG.ps1`, eliminating manual path configuration in `PHASE_StaMPS.mlapp`.
- Bidirectional Python interpreter sharing between PHASE and StaMPS: `setupPythonEnvironment` writes the chosen interpreter path to `%APPDATA%\PHASE\python.txt` on Windows so StaMPS can reuse it.
