# PHASE v7.5.0

More control over the tropospheric correction of PHASE StaMPS (TRAIN), a way to check what it removed, and an optional new provider: ERA5.

- **Changed processing sequence (every TRAIN run).** PHASE now unwraps first without correction, prepares the correction from that unwrapped phase, then runs Step 7 and Steps 6 to the last step with the correction as configured. Unwrapping, SCLA, SCN and correction files of earlier runs are deleted before the first unwrapping, so a rerun never reuses a correction computed with other settings. Rerun results can differ slightly from v7.4.
- **Estimation and evaluation areas.** In **Atmospheric correction**, draw on the map the known stable area used to fit the linear height–phase correction, and a separate stable area used only to evaluate it. Neither changes the displacement reference. Without an estimation area the whole AOI is used, as before, and PHASE warns that height-correlated deformation may be removed.
- **Check what the correction did.** After a TRAIN run the page shows, per acquisition and per PS, the displacement before and after the correction and the removed component, with metrics on the evaluation area: dispersion, correlation and slope with height (mm/km), and the change of velocity and annual amplitude of each PS. These are diagnostics, not proof that real deformation was kept. **Export assessment** writes tables, figures and the full comparison to the run's exports.
- **Controlled comparison (optional, off by default).** When on, a run started at Step 5 or earlier keeps a copy of the Step 5 inputs; **Build correction-off comparison** then reprocesses them without correction in a separate branch, so before and after differ only by the correction. It takes extra time and disk space.
- **ERA5 (optional).** A third method computes the tropospheric delay of each PS from ERA5 pressure-level data (Copernicus CDS, PyAPS), at the acquisition time. It needs a free CDS account, the acceptance of the ERA5 pressure-level licence and a CDS API key. The **ERA5 access** card guides the setup: paste the key and choose **Verify and save**; the page shows each stage as it runs (installing the ERA5 Python packages the first time, checking the key with CDS, saving it) and then the outcome. The key is kept in your user profile, never in projects, exports or logs, and ERA5 files are cached per user.
- **TRAIN linear fit on a stable area fixed.** With a stable area, the TRAIN linear estimator fitted the PS outside the area instead of those inside. PHASE corrects the TRAIN copy it installs (the original file is kept).
- **A cleaner interface.** All modules share one design: a run monitor with stages and times, a project home with recent projects and AOI thumbnails, TS Points as a page with the series of the listed points, their mean and spread, a chart cursor and rate histograms, and a gallery of PHASE Model result figures.

Update PHASE from the hub (**Check for updates**), close MATLAB and relaunch from the application shortcut. Confirm **v7.5.0**. Installations older than v7.2.9 must update to v7.2.9 first.

# PHASE v7.4.1

Maintenance release for spatio-temporal uncertainty, covariance settings and reproducible export/cross-validation operations.

- **Automatic STC uncertainty corrected (1D and 2D).** Propagation now uses the influence of the background fit actually performed, including signal/nuisance correlations and first-epoch re-referencing. Displacement predictions and outlier selection are unchanged. Rerun Automatic STC modeling to regenerate corrected uncertainties; preprocessing and PSI do not need to be repeated.
- **Covariance choices by dimension.** STC1D Automatic and Custom now use the covariance models selected in the 1D panel. Gaussian-times-cosine remains available for time and 1D space; the 2D spatial covariance offers Gaussian and Exponential. Old profiles with a 2D spatial cosine require an explicit replacement before running.
- **Unwrapping export safety.** Corrections are tied to the exact detection displayed. Changing the detection settings or source data requires checking the export again before applying selected groups. Source exports remain unchanged.
- **Reproducible cross-validation.** Completed folds are reused only when input, engine, settings, withheld points and scientific code/runtime fingerprints agree. Historical STC1D captures reproduce their recorded covariance choices with an explicit warning.
- Application and Windows/macOS/Linux installer version labels are aligned.

The local numerical audit passed 24 synthetic model scenarios with independent covariance equations and conditional Monte Carlo checks. This is a numerical regression check, not a new field-data accuracy or uncertainty-calibration claim. Development tests and datasets are not included in the repository or installers.

Update from **Check for updates**, close MATLAB and relaunch PHASE from the application shortcut. Confirm **v7.4.1**. Installations older than v7.2.9 need a fresh installation for the reorganized layout.

The macOS DMG is ad-hoc signed, not Apple-notarized. Linux has automated build/runtime checks but no new real-data PSI acceptance test in this release.

# PHASE v7.4.0

Two new tools in PHASE StaMPS that work on the displacement export of a finished run, without running StaMPS again. Each writes a new export next to the original, which is never changed. Also fixes the reading of the CSV export in PHASE Model.

- **Unwrapping check.** Finds jumps of a whole number of half wavelengths (about 27.7 mm for Sentinel-1, 15.5 mm for COSMO-SkyMed) shared by neighbouring PS: the signature of a phase-unwrapping error. Each group found is shown on the map and marked as a wrong single epoch (corrected by default), a step with an abrupt edge or an edge that cannot be tested (corrected only if you tick it), or a step that fades out, likely a real movement (never corrected). **Create corrected export** writes `<export>_unwNN` and lists every correction in its `_series.json`.
- **Reference area.** Refers the displacements and velocities to another area, as StaMPS does for its own reference. Click the map to centre the new circle; the page previews the PS in the area, how uniformly they move (a warning appears above 1 mm/year), the velocity shift and the mean series of the area. **Suggest stable areas** proposes the three least dispersed areas and shows how much the results change among them: the uncertainty due to the choice of reference. **Create re-referenced export** writes `<export>_refNN`; PHASE Model then shows the new reference area.
- Both pages can start from any export of the run, so a corrected export can then be re-referenced. Exports written from this version on also record the radar wavelength and the date from which the epochs are counted.
- **PHASE Model reads the CSV export.** Selecting the `.csv` displacement export of PHASE StaMPS in PHASE Model gave an error or wrong values; only the `.xlsx` worked. Both formats are now read the same way. CSV files saved by Excel with a European locale (`;` separator, decimal comma) are accepted too.
- **Projects always live outside the PHASE installation.** PHASE Preprocessing and PHASE Model opened without a project now ask for one instead of writing into the PHASE folder, and no module accepts a project folder inside the installation (it would be replaced by the next update).
- PHASE Model finds geoSplinter from the installation folder, whatever the current MATLAB folder is. Windows installer: unused code from PHASE 6 removed.

Update PHASE from the hub (**Check for updates**), close MATLAB and relaunch from the application shortcut. Confirm **v7.4.0**. Installations older than v7.2.9 must update to v7.2.9 first.

## PHASE v7.3.0

Code reorganization and two Displacement Modeling fixes. Project folders are unchanged.

- **Temporal-only models: no more spurious long harmonic.** On series with a settlement step, the Fourier search could keep a period of about half the series length (for example 732 days on a 4-year series), which the trend should explain. Periods longer than 548 days are now rejected and left to the splines; the limit can be changed in Model (**Maximum Fourier period**). Annual signals are unaffected. Rerun temporal-only models of settling areas to update them.
- **2D GeoTIFF exports were upside down.** `_model.tif` and `_uncertainty.tif` of 2D models were mirrored north-south; they are now written north-up. Rerun 2D models whose GeoTIFFs you use in a GIS.

- **Update to v7.2.9 first.** The in-app updater of v7.2.8 and earlier cannot apply this release (it reports an incomplete update). Installations on v7.2.9 update normally; older ones can update to v7.2.9 only while it is the latest release, otherwise reinstall PHASE with the installer below.
- Clearer folders: all MATLAB code is in `matlab/`, the interfaces in `ui/`, the Python steps in `python/`, geoSplinter in `bin/` and map data in `data/`. Development material (tests, notes, examples) is no longer distributed. The README describes the layout. The scripts that reproduce the results of the PHASE paper are in `paper/` (not installed).
- The application packages lose the `beta` suffix: `phase_preprocessing`, `phase_stamps` and `phase_model`. `PHASE_Preprocessing`, `PHASE_StaMPS` and `PHASE_Model` (in `matlab/`) open the single modules; the `*_beta` launchers are removed. Scripts that called `phase_*_beta` functions directly must use the new names.
- If you run PHASE from a manual checkout instead of the installer shortcut, start it with `PHASE_Hub` from the PHASE folder: it adds `matlab/` to the MATLAB path.

Update PHASE from the hub (**Check for updates**), close MATLAB and relaunch from the application shortcut. Confirm **v7.3.0**.

## PHASE v7.2.9

Maintenance release that prepares the code reorganization. Processing and results are unchanged.

- **Updater ready for the new folder layout.** Each update package now lists the files it must contain, and the updater checks the package against that list. The next release can therefore move the MATLAB packages out of the old `*_beta` folders without breaking in-app updates. **Install this update before the next one:** an installation older than v7.2.9 cannot apply the reorganized release and would need a fresh install.
- Every MATLAB function, Python script and JavaScript interface function is now documented (`help` works for all functions); a code style guide is in `Documenti/CODE_STYLE.md`.
- Removed unused code: the archived PHASE 6 App Designer files, obsolete patch scripts and their tests, the unused ASF `download` mode of `downloadasf/controller.py`, `deg2utm.m`, `f1DEmpCovEst_fast.m` and `pythonScripts/downloader_update_images.py`.
- The PHASE Manual is unchanged (7.2.8). The macOS installer of v7.2.8 can still be used: install, then update from the hub.

Update PHASE from the hub (**Check for updates**), close MATLAB and relaunch from the application shortcut. Confirm **v7.2.9**.

## PHASE v7.2.8

- **Temporal-only uncertainty fixed.** When collocation is skipped, the spline uncertainty now uses the full covariance of the spline coefficients instead of a diagonal one. With the first-epoch reference introduced in 7.2.7, the diagonal approximation overestimated the exported standard deviation several times (e.g. 3.9 mm instead of 0.9 mm with 1.5 mm noise). Displacements are unchanged.
- Synthetic temporal benchmark (`tools/paper/benchmark_temporal_synthetic.m`): new non-stationary seasonal scenario (year-to-year amplitude modulation with decelerating settlement) and a coverage check of the formal uncertainty; new `tools/paper/plot_benchmark_temporal.m` for publication figures.
- Update the English **PHASE Manual** uncertainty section and align application and installer versions.

Update PHASE, close MATLAB and relaunch from the application shortcut. Confirm **v7.2.8**. Rerun the temporal-only Displacement Modeling to refresh the uncertainties; PSI and spatio-temporal results are unaffected.

## PHASE v7.2.7

- **Signal background first in the spatio-temporal models.** STC and DET (1D and 2D) now always estimate the polynomial background first and keep it as deformation. With **Estimate residual planes**, the orbital ramp and the epoch-wise atmospheric offsets or planes are estimated afterwards, only on what the polynomial cannot describe, and removed. A common temporal trend is therefore attributed to deformation instead of being absorbed by the atmospheric terms, and the temporal-trend corrections are available in both modes. DET follows the same order as STC; in STC the estimation error of both background parts enters the uncertainty.
- **Uncertainty referenced to the first epoch.** Exported uncertainties are now referenced to the first output epoch, like the displacements: they are zero there and grow with the temporal and spatial distance from the data. The temporal-only pathway now also references the modeled displacement to the first epoch (it was referenced to the master).
- STC keeps the background of the last iteration even when the two LSC iterations have not converged.
- Automatic spatio-temporal runs save their inputs (`files/modelInputs.mat`) and the estimated noise variance, so a run can be reproduced or cross-validated with the new scripts in `tools/paper/` (synthetic temporal benchmark and spatial cross-validation).
- Update the English **PHASE Manual** modelling-controls section and align application and installer versions.

Update PHASE, close MATLAB and relaunch from the application shortcut. Confirm **v7.2.7**. Rerun Displacement Modeling to obtain the new background order and the first-epoch uncertainties; PSI results are unaffected.

## PHASE v7.2.6

- **COSMO-SkyMed master selection based on expected coherence.** PHASE now computes the perpendicular baseline of every CSK acquisition from the orbit state vectors and the Doppler centroid, and ranks each one by the mean coherence it would give as master (temporal, perpendicular and Doppler decorrelation; Hooper et al., 2007). The critical baseline is derived from the sensor's wavelength, range bandwidth and the AOI geometry.
- **Weather screening over the AOI.** Automatic master selection takes the five best-ranked acquisitions and picks the first without rain in the 24 h before acquisition and without snow cover, using the Open-Meteo archive (ERA5 precipitation, ERA5-Land snow depth) on every cell that touches the AOI. The previous rule (temporal centre, late summer, daily rain at the AOI centre) remains as fallback when orbit metadata are unavailable.
- **Baselines and weather panel** in the CSK master step: baseline plot coloured by expected coherence, candidate ranking with weather status, and a map of the weather cells. It fills automatically during the run; with a manual master, **Show baselines** computes it on demand and a click on a date sets it as master.
- **Stack geometry check.** CSK preprocessing stops before SNAP when the acquisitions mix orbit direction, look side, polarisation or beam (incidence difference beyond the critical wavenumber-shift value). CSK and CSG acquisitions can still be combined.
- Fix the StaMPS heading fallback when `parms.mat` stores NaN.
- Update the English **PHASE Manual** to 7.2.6 with the CSK stack check, the baseline and expected-coherence model, the weather screening and the new panel, with references. The PDF and an editable Overleaf source ZIP are release assets.
- Align application and Windows, macOS and Linux installer versions.

Update PHASE, close MATLAB and relaunch from the application shortcut. Confirm **v7.2.6**. Existing projects are unaffected; the new master selection applies when CSK master processing is run again.

## PHASE v7.2.5

- Extend close zoom to level 23 across the shared search, preprocessing AOI, PSI area/quality and modeling AOI maps, as well as the radar-grid panel. Fit small geographic extents directly; satellite tile requests remain capped at level 18 and are magnified at closer views.
- Publish the updated English **PHASE Manual 7.2.5** as a PDF and an editable Overleaf source ZIP, preserving the existing LaTeX layout, colours and scientific diagrams. Cover PSI suitability, CSK ground AOIs and DEM normalization, optional PSI sub-areas, Radar grid & PS, Automatic/Custom modeling, residual/covariance controls, query points and component outputs.
- Replace obsolete manual instructions about mandatory DEM NoData=0 and hidden advanced PSI parameters. Explain current uncertainty/reference conventions and distinguish screening cells from radar sampling cells.
- Align application and Windows, macOS and Linux installer versions. Existing data, model settings and scientific processing results are preserved.

Update PHASE, close MATLAB and relaunch from the application shortcut. Confirm **v7.2.5**. Existing PSI and modeling projects can use the maps without reprocessing. The manual is also linked from the repository README; its versioned source ZIP can be uploaded to Overleaf with `main.tex` selected.

## PHASE v7.2.4

- Fix the radar-grid map's inherited level-13 wheel-zoom limit. The **Radar grid & PS** panel now supports zoom up to level 23 to inspect individual radar sampling cells. Other map panels retain their existing limits in that intermediate patch; 7.2.5 extends them too.
- Keep satellite tile requests capped at level 18 and magnify the basemap at closer zoom without suggesting additional imagery resolution. Grid and candidate coordinates remain unchanged.
- Retain grid curves for cells intersecting a narrow viewport even when no pixel centre lies inside it. Candidate counts still refer only to the actual viewport.
- Align the app and Windows, macOS and Linux installer versions to 7.2.4.

Update PHASE, close MATLAB and relaunch it from the application shortcut. Verify **v7.2.4**, then open **StaMPS PSI → Radar grid & PS** and zoom with the mouse wheel or trackpad. No PSI rerun is required.

## PHASE v7.2.3

- Add **StaMPS PSI → Radar grid & PS**, a navigable map using the diagnostic exporter's existing radar geolocation and candidate selection history. Pan, zoom, fit the area, colour by amplitude dispersion or selection stage, filter stages and inspect point values.
- Adapt grid detail to the viewport. Bound browser payloads to 40,000 displayed candidates and 512 samples per grid curve; disclose subsampling without changing the complete source table or scientific PSI processing.
- Export both diagnostic maps for the current geographic extent as PNG and editable MATLAB FIG, together with the complete candidate CSV and metadata. Publish the files in the existing project export location.
- Remove the former **Export radar-grid diagnostics** toggle and automatic diagnostic-map generation from the Export tab. Existing saved configurations and result files remain usable; the new panel owns viewing and map export.
- Break diagnostic grid curves at missing/invalid geolocation and align application and installer versions across Windows, macOS and Linux.

Update PHASE, close MATLAB and relaunch PHASE from its application shortcut. Verify **v7.2.3**. Open an existing dataset, then **StaMPS PSI → Radar grid & PS**. Steps 1–4 must have completed; no PSI rerun is needed. Use **Export maps & CSV** to save the maps for the current extent and the complete candidate table. Both exported maps show all candidate stages in that extent; interactive filters do not discard source data.

The radar grid represents sampling, not physical SAR resolution. Retained points are patch-local weeding survivors; merging and later StaMPS steps may change the final set. The macOS DMG uses ad-hoc signing and is not notarized.

## PHASE v7.2.2

- Install missing Rasterio/NumPy support automatically in the interpreter used by PSI quality screening, before processing the stack. Verify WGS84 GeoTIFF compression, writing and reading rather than only checking imports.
- Prepare dependencies during update downloads with the new updater. On the first managed launch of each release, complete the check and installation even when an older updater applied the package. Screening also rechecks a different Python interpreter selected for a project.
- Validate GeoTIFF support in fresh Windows, macOS and Linux installations. Use wheel-bundled GDAL/PROJ databases within the Python process when MATLAB or Conda supplies incompatible environment paths.
- Keep PHASE usable if optional dependencies cannot be downloaded; report the failure and retry on the next launch or quality-map build. Align app and installer versions to 7.2.2.

Update PHASE, close MATLAB and relaunch PHASE from its application shortcut. The first launch checks Python support and installs missing packages; keep the internet connection active and wait for the check to finish. Confirm **v7.2.2**, then choose **Preprocessing → PSI suitability → Build quality map**. No manual pip command or preprocessing rerun is required.

The macOS DMG uses ad-hoc signing and is not notarized.

## PHASE v7.2.1

- Fix quality screening after automatic master selection: read the actual Sentinel-1 or CSK master product path from the preprocessing configuration, including Windows paths, instead of using a stale saved date.
- Resolve older projects from a retained master or one complete export. Refuse ambiguous exports, identify missing input paths clearly and avoid creating empty export folders when inputs are missing.
- Move larger **Build quality map**, **Fit area** and **Open exports** buttons below the PSI suitability title, above the map.
- Align application and Windows, macOS and Linux installer versions. Preserve preprocessing products, StaMPS/TRAIN runtimes and scientific processing settings.

Update PHASE, close it and restart it; verify **v7.2.1**. Open the existing project, then **Preprocessing → PSI suitability → Build quality map**. **No preprocessing rerun is needed.**

The macOS DMG uses ad-hoc signing and is not notarized.

## PHASE v7.2.0

- Add automatic preliminary PSI suitability maps after preprocessing, before optional SNAP-product cleanup. Inspect stack coverage, normalised amplitude stability, retained-interferogram coherence and terrain mapping risk without changing StaMPS preparation, selection, weeding or displacement modelling.
- Add a PSI suitability page consistent with the hub, with English controls, selectable layers, opacity and per-cell values/reasons. Show the same layers on the optional PSI sub-area selection map.
- Export WGS84 GeoTIFF indicator layers, a reproducibility report and PNG/editable FIG overviews under `INSAR_<master>/quality/`. Rebuild maps for existing exports without repeating preprocessing; explicitly retain missing indicators as not evaluated when optional SNAP products are no longer available.
- Gate terrain screening on agreement between the native SNAP orbit model and the exported radar grid. Report folding, back-facing slopes and coordinate inconsistency at the declared analysis scale. This remains preliminary screening, not a validated exhaustive layover/shadow mask or a probability of PS recovery.
- Stream long stacks in bounded blocks and limit open file mappings. Detect source changes, new acquisitions, malformed reports and concurrent modifications before accepting a cached or newly built map. Missing evidence cannot produce a favourable class, and high radiometric stability cannot cancel observed terrain risk.
- Improve the read-only single-ZIP diagnostic collector with stack support and candidate/selection/export comparisons. No personal test datasets are included.
- Align the application and macOS, Windows and Linux installer versions. Verify 298 Python tests, MATLAB quality/export/mask regressions, the web interface and native SNAP geometry on the supplied CSK metadata/DEM. Windows and Linux release builds run their platform checks in GitHub Actions.

## Updating and trying the quality map

Use **Check for updates**, download the update, close PHASE/MATLAB and restart PHASE to apply it. Confirm **v7.2.0**.

Open an existing processed project, then **Preprocessing → PSI suitability → Build quality map**. This does not rerun SNAP preprocessing. If the project cleanup removed optional interferograms or terrain metadata, the corresponding indicators remain not evaluated. Future preprocessing runs generate the maps automatically before cleanup.

The screening classes are Favourable, Intermediate, Unfavourable and Not evaluated. They are explicit diagnostic rules, not calibrated PS probabilities. A favourable area is not guaranteed to produce persistent scatterers. See `Documenti/PSI_quality.md` for definitions, thresholds and limitations.

The macOS DMG uses ad-hoc signing and is not notarized. Existing StaMPS/TRAIN runtimes and project data are preserved by the engine updater.

## PHASE v7.1.16

- Select CSK ground AOIs with SNAP's native orbit and DEM model before subsetting. Sample DEM pixel centres and AOI boundaries, and retain one registration-window halo. Complex SAR data stay in the original radar grid; the scientific phase operators are unchanged.
- Apply an exact preprocessing ground-AOI mask during PSI preparation, including full-area mode, so the registration halo is not included in PSI results. Show the requested AOI together with DEM-corrected coverage in the PSI map. Measure and save geographic occupancy from the actual export; scene edges, shadow and layover may leave physical coverage gaps.
- Save crop/DEM provenance and verified product inventories. Refuse resuming old ellipsoid-geocoded CSK crops or changed AOI/DEM inputs, and exclude stale products from previous runs without deleting them. Existing results remain available.
- Normalize external DEM NoData in a cached, verified GeoTIFF for CSK and Sentinel-1. Prefer zero; preserve valid zero elevations with an unused integer sentinel when needed. Preserve the source file, raster grid, valid elevations, scale/offset and vertical datum. Process in bounded strips and verify checksums before cache reuse.
- Prepare Rasterio through installers and for existing processing interpreters. Ship the auditable Java source, Java 8 bytecode and checksum manifest for the SNAP geometry bridge; users do not need a JDK. Support short Java classpaths on Windows.
- Include the single-ZIP, read-only CSK diagnostic collector. Align application and Windows/macOS/Linux installer versions to 7.1.16.
- Validate MATLAB crop/resume/mask orchestration and Python normalization, inventory and packaging tests. Exercise the native SNAP geometry model with the supplied CSK metadata and DEM. A complete run on the original CSK HDF5 stack remains to be validated on the affected installation; validation is not a guarantee of PS density.

## Upgrading an existing CSK project

Update PHASE, restart it and verify v7.1.16. Keep the previous project; create a new project, import the original CSK acquisitions, select the original external DEM and desired ground AOI, then run preprocessing from Step 1 with master processing enabled. Check the DEM-corrected PSI coverage before preparing StaMPS from Step 1. Do not reuse the previous cropped master/slaves or PSI preparation.

SNAP's World View of a radar product can retain its approximate geocoding and include the registration halo. Use the DEM-corrected PSI map and its requested-AOI overlay to assess ground coverage. No manual map shift or pre-projection/resampling of complex images is required.

## PHASE v7.1.15

- Refuse CSK resume when existing master/slave crops were created for a different AOI; preserve original graph provenance and explain when Step 1 with master processing is required. Retain ten decimal places when writing AOI bounds.
- Read the external GeoTIFF DEM's declared GDAL NoData value (Classic TIFF/BigTIFF, both byte orders) and propagate it to CSK interferogram, topographic phase removal and terrain correction operators. Log an explicit warning when no value is declared.
- Exclude invalid/NoData SNAP geolocation from full-area PSI preparation through the native StaMPS mask, as already done for polygon processing. Refuse resuming old candidates with invalid coordinates; do not change valid source rasters or scientific selection thresholds.
- Preserve no-PS flags saved by StaMPS selection/weeding steps. Report empty patch merges and insufficient triangulation points explicitly instead of array-bound or Delaunay exceptions.
- Propagate failed CSK SNAP stages and retain their output in logs; stop Windows slave pipelines after failed stages.
- Verify MATLAB resume/mask/StaMPS control-flow regressions and Python NoData/error propagation. Real-data CSK reprocessing is required to validate coverage and coherence; these fixes do not guarantee PS retention or recover missing DEM data.
- Align application and Windows/macOS/Linux installer labels to 7.1.15.

## PHASE v7.1.14

- Add an optional PSI processing-area switch in StaMPS Project configuration: use the full preprocessing export (default), or draw a polygon on the shared interactive satellite map.
- Convert the geographic polygon into the native `mt_prep_snap` exclusion mask before amplitude normalization and PS candidate selection. Read SNAP big-endian geolocation rasters in bounded chunks; preserve all source raster files. Each polygon/master uses an isolated sibling `_AOI_` PSI dataset with separate results, visible in the hub.
- Save the polygon and source-grid metadata in `psi_area.json`, including a copy beside published exports. Resume checks reject changed geolocation/area metadata or missing preparation; a new sub-area must start with data preparation and StaMPS Step 1.
- Remove the Show all parameters checkbox: all StaMPS parameters are always visible, with existing method-dependent fields retained.
- Verify radar byte/row ordering, invalid pixels, date-line polygons, dataset isolation and resume guards in MATLAB. Exercise the installed Apple Silicon `mt_prep_snap`, calamp and candidate-extraction binaries on a synthetic stack with the mask; full real-data PSI validation remains to be performed.
- Align application and installer version labels to 7.1.14.

## PHASE v7.1.13

- Fix the COSMO-SkyMed runner referencing the Sentinel-1-only `update_processed_run` variable after master processing. Sentinel-1 update mode is unchanged.
- Stage manually selected CSK masters in the same date-folder layout used by automatic selection. Fail explicitly when the selected acquisition is absent; support previous flat manual-master layouts in the subset script.
- Propagate nonzero SNAP master exit codes and detect missing master output. Stream and save master-selection/subset diagnostics, including exceptions and GPT output, instead of returning success without a product.
- Create a persistent preprocessing run log before loading input settings, retaining MATLAB errors that occur before SNAP starts. The run monitor prints the full log path; logs remain under the project's preprocessing/logs folder.
- Verify automatic/manual Python flows, legacy flat input, missing acquisition, failed GPT and missing product. Exercise the actual MATLAB runner through master-to-slave handoff using controlled GPT/slave processes; a real-data CSK/SNAP run remains to be validated on the affected imagery. DEM settings and SNAP operators are unchanged.
- Align application and all installer versions to 7.1.13.

## PHASE v7.1.12

- Fix certificate verification failures in the macOS updater when Python's default CA store is incomplete. Preserve system/custom trust roots and additionally load certifi's CA bundle for both GitHub release metadata and asset downloads/redirects.
- Keep certificate-chain and hostname verification enabled, together with the existing release URL validation and SHA-256 archive verification. If certifi is unavailable, retain verified system trust; never retry with unverified TLS.
- Declare certifi explicitly in Windows dependency preparation (macOS/Linux already install it). Test empty/default CA stores, missing/invalid certifi, HTTPS contexts and checksum validation on Windows Python 3.14 as well as Linux.
- Verify the fix with the Python 3.11 interpreter of the affected macOS installation against both GitHub endpoints. A development installation blocked before contacting GitHub can bootstrap by running the new DMG once, using its existing installation destination.
- Align application and Windows/macOS/Linux installer versions to 7.1.12. Projects and scientific calculations are unchanged.

## PHASE v7.1.11

- Include Pillow explicitly in Windows/macOS/Linux Python dependencies. Check existing Python installations as well as newly installed ones and verify actual PNG embedding into XLSX during installation.
- Before modelling, check openpyxl/Pillow in the exact report interpreter, automatically install missing packages and verify in a fresh process. Remove the interactive command-window package prompt.
- Preserve saved modelling/workbook data when formatting fails, but report an incomplete report instead of successful processing. Quote Python executable paths containing spaces.
- Test PNG embedding in all seven report sheets and unchanged numerical values. CI also checks reports on Windows Python 3.14, matching the reported interpreter.
- Align application and all installer versions to 7.1.11. Scientific modelling and uncertainty equations are unchanged.

## PHASE v7.1.9

- Fix Windows installation on PCs with an existing Git: prepare PHASE's pinned private Triangle DLL runtime independently of the Git used for cloning.
- Repair incomplete Portable Git caches even when git.exe exists; require the requested runtime files and successful extraction. Refresh all three Triangle DLLs together, including files left by previous/manual attempts, then run the real three-point edge-generation check.
- Report a native-executable/runtime failure accurately, referring to the preceding log instead of incorrectly blaming SNAPHU, antivirus or the network.
- Windows CI now calls the production installer helpers and tests system Git with an absent cache, recovery of a missing cached DLL and invalid local DLL, and complete-cache reuse without another download.
- Retry the new installer using the same destination; no deletion of projects or reinstall of MATLAB/SNAP/Python/system Git is needed. App and all installer versions aligned to 7.1.9; scientific calculations unchanged.

## PHASE v7.1.8

Consolidated custom-model workflow with interface refinements, following the completed user validation. Existing deterministic reduction, covariance estimation, collocation, outlier rejection and uncertainty calculations are unchanged.

- Replace the hub's alerts wording with relative anomalies.
- Display the loaded AOI shapefile on the satellite basemap directly below its path. Preserve pan/zoom and multipart boundaries while hiding drawing tools in file mode.
- Select **Enter expression** or **Load MATLAB function (.m)** at the top of the custom panel. Show only the active source, preserve both values when switching, and evaluate only the selected one. Older profiles retain their original source.
- Align optional X/Y coordinate origins on one row below the coordinate convention. Make preview full width and explain that it evaluates current/initial values without fitting.
- Order temporal and spatial covariance controls as model, bin/manual value, suggested/maximum length. Put shared refinement in a separate secondary section with explanatory text.
- Group outputs under **Extrapolate PS** and **Interpolate query points**. No temporary example/test actions remain in the interface.
- Align app and Windows/macOS/Linux installer versions to 7.1.8. Automated checks cover source selection, configuration compatibility, interface navigation/layout and scientific regressions. Linux remains experimental; the macOS DMG remains unsigned/not notarized.

See the [custom-model guide](Documenti/PHASE_7_1_CUSTOM_MODELS.md).

## PHASE v7.1.7

- Remove the temporary temporal-example button from the custom panel.
- Add **Restore automatic residual trend** for custom DET/STC, enabled by default. Disabled treats the removed field as a systematic observation component; residual modelling remains unchanged. Propagate uncertainty for the selected target, including shared-data and assigned-parameter cross terms.
- Export both the removed `TemporalTrend_mm` and applied `RestoredTrend_mm`; total = custom + restored trend + residual. Record the target choice in JSON/MAT.
- Enable the native automatic temporal check by default and inspect individual PS as well as the AOI mean. Supported local trends can refit the existing polynomial with time-space interactions, preserving native uncertainty and outlier rejection. Guard new terms against rank deficiency.
- Preserve automatic STC atmospheric-offset semantics: Auto diagnoses without adding a confounded common trend in residualAtm mode.
- Correct degree-three 1D STC reconstruction so observation predictions include the quadratic terms too.
- Align app and all installer versions to 7.1.7. Conditional uncertainty excludes model-selection uncertainty and regularisation bias; detrending does not certify stationarity.

## PHASE v7.1.6

- Simplify the custom panel by removing residual-mean and full assigned-covariance editors; preserve existing profile settings with a contextual indication when active. Fixed-parameter standard deviations remain in the parameter table.
- Add a temporal quadratic example: estimated a*t + b*t², no function-file override, and automatic displacement referencing. Existing model configurations remain unchanged until the example is selected.
- Keep automatic residual-field correction and component exports, allowing comparison of the time-only custom contribution with the full prediction.
- Align application and all installer versions to 7.1.6.

## PHASE v7.1.5

- Correct automatic residual-field selection after custom modelling: temporal validation determines whether observed trends are removed. Spatial validation guides regularisation and reports prediction coverage; it no longer vetoes an observed temporal correction.
- Refine the automatic regularisation search while retaining the native polynomial and cubic spline bases, original outlier filter and covariance estimators.
- Subtract the selected additional mean before residual modelling and restore it at PS, grid and query locations with shared-data uncertainty propagation.
- Retain covariance plots and numeric checks; no residual diagnostic figures are generated.
- Verify covariance/derivative oracles, four custom paths, noise/oscillation safeguards, and a valid covariance that decays over the full finite observation range. Detrending does not certify stationarity; output uncertainty remains conditional on model selection and regularisation.
- App and installer versions aligned to 7.1.5 on all platforms.

## PHASE v7.1.4

- Group temporal/spatial covariance controls in the 1D model / 2D model pages.
- Save custom and automatic figures together in the run figures folder, with PNG and editable FIG; add editable final-frame snapshots alongside animations.
- Automatically validate additional space-time residual mean fields for custom DET/STC in both dimensions, using native polynomial/cubic spline bases and temporal/spatial holdouts. Keep the supported common correction when spatial validation fails. No extra user controls.
- Preserve the fixed custom model and original outlier rejection. Propagate shared-data cross covariance and assigned-parameter uncertainty through the selected additional mean fit.
- Remove residual diagnostic figures from PHASE output; retain original covariance plots and numeric diagnostic files.
- Export candidate selection diagnostics and covariance review checks. Detrending does not certify stationarity; selected-field/regularisation uncertainty and bias are excluded from conditional output uncertainty.

## PHASE v7.1.3

- Size Excel report columns from displayed numeric values, including large UTM coordinates.
- Store additional custom-model outputs under files/customModel; restore the original native two-panel covariance figure.
- Add AOI source spacing and wrap long sidebar result/error paths.
- Add optional residual temporal diagnostics and linear/quadratic correction for automatic/custom DET/STC in 1D/2D. Defaults diagnose only. Custom correction propagates shared-data and assigned-parameter uncertainty; automatic correction reuses the native polynomial and uncertainty path. Outlier rejection is unchanged.
- Add optional suggested/maximum spatial and temporal e-folding lengths and bounded refinement for STC covariance fits. Empty controls preserve the native fit.
- Export observation-level subtraction checks and separate custom-model/temporal-trend contributions. Common AOI trend correction does not remove spatially varying trends; per-PS diagnostics are included.
- Automatic STC atmospheric per-epoch means cannot be separated from an additional common temporal trend: use Diagnose only or cleanObs.
- Fix missing candidate preallocation in automatic DET2D on small datasets.
- App and installer versions aligned to 7.1.3.

Validation: numerical covariance oracle, derivative and remove/restore checks; four custom and four automatic native integration paths. Linux remains experimental. macOS installer remains unsigned/not notarized.

See the [custom-model guide](Documenti/PHASE_7_1_CUSTOM_MODELS.md).

## PHASE v7.1.2

- Custom STC now saves temporal/spatial covariance plots as PNG and editable
  FIG, plus CSV curves and contributing pair counts. Plots distinguish the
  marginal fits from the common-amplitude kernel actually used in prediction.
- Custom DET/STC save residual-mean diagnostics by acquisition and PS. These
  diagnostics do not enforce zero residual mean or modify the fitted model.
- Outputs now offers a GUI list of station ID, WGS84 longitude and latitude,
  alongside TXT/CSV loading. Save writes query_points_gui.txt in the project;
  both input methods use the same prediction path.
- Custom point exports include date, station ID, coordinates, deterministic
  and residual contributions, total LOS displacement and conditional standard
  deviation. Point predictions use the first input acquisition as temporal zero.
- Fixed X/Y query-file detection and numeric IDs in existing report exports.
- Existing STC covariance plots can be recovered from custom_model.json
  without repeating processing; older results cannot supply missing pair counts.
- App and installer versions aligned to 7.1.2. Automatic scientific engines,
  custom fitting equations and the original outlier filter are unchanged.

**Validation:** all four custom DET/STC entry tests check figure/CSV creation
and agreement of query predictions with the same grid coordinate. Query TXT
round-trip and GUI editing are tested. Real-project GNSS agreement still
requires matching LOS/sign, spatial reference and temporal zero, and review
of the empirical covariance/residual diagnostics. Linux remains experimental;
the Apple Silicon DMG is unsigned and not notarized.

See the [custom-model guide](Documenti/PHASE_7_1_CUSTOM_MODELS.md).

## PHASE v7.1.1

This update simplifies custom deterministic modelling and accelerates native
STC prediction without changing the automatic engines or outlier rejection.

- Automatic / Custom labels and automatic spatial centering; coordinate
  overrides are optional and expanded when non-default values are saved.
- Custom time starts at the first acquisition. The separate time-offset
  control is removed. Models previously using a nonzero offset must express
  that temporal origin inside their function before rerunning.
- STC memory budget in GiB and clearer output time spacing in days.
- AOI source selection precedes the map, with separate shapefile/drawing modes.
- Stage progress for filtering, deterministic fitting, covariance fitting,
  factorisation, and grid/PS/query predictions including uncertainty.
- Equivalent whitened uncertainty equations avoid repeated dense products;
  prediction blocks are larger and bounded in memory. On a synthetic
  fixed-model benchmark (1,200 observations, 800 queries), prediction was
  approximately 9x faster; this is not a full-pipeline performance guarantee.
- App and installer versions aligned to 7.1.1. Private real-project input is
  excluded from Git and source-release builds.

**Validation:** all four custom DET/STC entry integrations, covariance oracles,
Monte Carlo and assigned/estimated-parameter checks passed. Real-project GUI
validation of this update remains the next test. Linux remains experimental;
the Apple Silicon DMG is unsigned and not notarized.

See the [custom-model guide](Documenti/PHASE_7_1_CUSTOM_MODELS.md).

## PHASE v7.1.0

PHASE 7.1 adds an optional user-defined deterministic model for 1D/2D
spatio-temporal displacement modelling, with the existing automatic workflow
remaining the default.

- Define a numerical expression or select a MATLAB function; assign fixed
  parameters or estimate bounded parameters from the observations.
- Custom DET/STC subtract the custom model once, apply the native residual
  spline/covariance/collocation steps and restore the model at PS, grid and
  query locations. The four automatic engines and outlier rejection are unchanged.
- Diagnose the residual mean, or explicitly estimate a constant residual offset.
- Fixed parameters default to zero uncertainty; optional standard deviations
  or covariance matrices are propagated, including induced cross terms in
  mixed fixed/estimated cases. Assigned errors are assumed independent of
  input observation errors.
- Added component, covariance, parameter and mean-diagnostic exports and a DSC
  quadratic space/time example. See the [custom-model guide](Documenti/PHASE_7_1_CUSTOM_MODELS.md).
- App and installer version labels are aligned to 7.1.0.

**Validation status:** native integration tests cover DET/STC in 1D/2D;
scientific checks include covariance matrix oracles, Monte Carlo, nonlinear
fits and assigned-parameter uncertainty. The new custom path is being released
for real-project testing and has not yet completed real-data validation.
Uncertainty is local and conditional on the selected residual model and
outlier mask; see the guide for its scope and assumptions.

**Existing installations:** use Check for updates, prepare the update, close
PHASE/MATLAB and relaunch PHASE from its installed launcher. Projects and
installed StaMPS/TRAIN runtimes are preserved. New installations can use the
platform installer below. The macOS DMG is unsigned/not notarized; Linux
remains experimental. MATLAB and SNAP remain separate prerequisites.

## Previous release: PHASE v7.0.6

PHASE v7.0.6 completes interrupted-update recovery on Windows when a staged
StaMPS Git pack file is read-only or temporarily locked. The updater now
merges missing runtime files from the installed engine without deleting or
overwriting matching staged files, and does not copy non-runtime `.git`
metadata into fresh updates. Projects remain untouched.

## Previous release: PHASE v7.0.5

PHASE v7.0.5 makes in-app updates recoverable after an interrupted apply.
If an earlier attempt copied StaMPS or TRAIN into `pending-update` but stopped
before replacing the engine, the updater now discards only that staged copy
and recopies the installed runtime. It no longer blocks every subsequent
launch with `PHASE release unexpectedly contains StaMPS`. New Windows
installers also show the updater's actual error rather than a generic message.
The engine update does not alter project files.

## Previous release: PHASE v7.0.4

PHASE v7.0.4 fixes Displacement Modeling failing with
`MATLAB:fopen:InvalidFileLocation` while creating a geoSplinter job. PHASE
now writes job files directly into the project's existing processing folders
and gives the native geoSplinter program short relative data paths. This
works even when the project is outside the installed engine or its path has
spaces. Folder creation is checked and reports the precise folder on failure.
The selected StaMPS Excel input and scientific model equations are unchanged.
The fix covers deterministic, stochastic, 1D and 2D modelling paths.

## Previous release: PHASE v7.0.3

PHASE v7.0.3 corrects a StaMPS Step 8 startup check introduced in v7.0.2.
The Windows Triangle build can return exit code 3 for the `-h` command even
when its DLLs are present; PHASE now tests the real `triangle -e` operation
on three temporary points and verifies that an edge file is produced. The
same functional check is used by the Windows, macOS and Linux installers.
No project data are changed. Installations updated to v7.0.2 can update in
the app, relaunch PHASE, and retry only StaMPS Step 8 after earlier steps
completed successfully.

## Previous release: PHASE v7.0.2

PHASE v7.0.2 repairs the Windows StaMPS Step 8 failure caused by missing
Triangle/MinGW runtime DLLs. The Windows installer now installs the three
required DLLs from PHASE's pinned Portable Git and verifies that Triangle can
start. Existing managed Windows installations repair Triangle automatically
before the next StaMPS run; no project files need to be moved. macOS and Linux
runtime installers now also check that their native Triangle binary starts.

- Satellite acquisition UTC is read from the SNAP master product instead of
  trusting an inconsistent `.diff.par` `center_time`. When master metadata is
  unavailable, PHASE warns that the fallback UTC should be verified before
  TRAIN/GACOS. StaMPS Step 8 does not use this UTC field.
- The StaMPS first-step selector now includes Steps 7 and 8, allowing a failed
  Step 8 to be retried without rerunning earlier PSI steps, provided they were
  completed successfully.
- All three installer UIs and the shared application version are v7.0.2. The
  in-app update replaces the PHASE engine while preserving project folders and
  the installed StaMPS/TRAIN runtime. As before, close MATLAB and relaunch
  PHASE from its installed launcher to apply a prepared update.

## Previous release: PHASE v7.0.1

PHASE v7.0.1 is a complete PHASE 7 installer/update, not a standalone script
patch. It keeps the unified Project / Preprocessing / StaMPS PSI / Displacement
Modeling hub and the one-installation, multiple-project workflow.

- Fixed ASF downloads that could fail on Windows when `progress.json.tmp` was
  locked during an atomic progress update. Progress writes now use unique
  temporary files, retry a transient lock, and cannot restart a SAR download.
  Download control files live inside the writable project rather than a
  machine-dependent system Temp location.
- StaMPS PSI saves validated configuration automatically when Start is pressed;
  an explicit Save remains available but is no longer required.
- All module sidebars and the hub read the installed PHASE release version,
  rather than showing stale 6.x module labels. The installers display v7.0.1.
- Preprocessing and Displacement Modeling now run from UI-independent MATLAB
  source engines. StaMPS uses a native processing context. Archived App
  Designer code remains under `legacy/` for reference and is not executed.
- Improved AOI CRS handling and scientifically descriptive displacement-model
  anomaly/report terminology. Existing PHASE 7 projects are not renamed.

**Upgrading from PHASE 6.x:** the in-app updater only supports managed PHASE 7
installations. Use the v7.0.1 installer once, then create or open a PHASE 7
project. Keep any old PHASE 6 installation and projects until the new workflow
has been verified; do not copy the old engine into the new installation.

## Previous release: PHASE v7.0.0

PHASE 7 brings Preprocessing, StaMPS PSI and Displacement Modeling into one
project-aware hub. Install PHASE once per computer; create projects anywhere,
with inputs, internal processing, results and logs kept separate. New projects
use `01_INPUT`, `02_PROCESSING_INTERNAL`, `03_RESULTS` and `04_LOGS`; existing
project layouts remain readable and are never renamed in place.

Windows and Apple Silicon macOS have completed guided preprocessing/PSI tests.
On macOS, StaMPS Step 8 and TRAIN `a_linear` have both completed and exported
time series. The Linux installer builds native StaMPS/TRAIN from the same
pinned fork revisions, but a real Linux PSI run remains unverified. The
Displacement Modeling module was not revalidated as part of the new macOS run.

Installers are provided for Windows, Apple Silicon macOS and Linux x86_64;
MATLAB and ESA SNAP remain separate prerequisites. A compatible v7 engine
package enables the in-app update button. The macOS DMG is **unsigned and
not notarized**; after a first blocked launch, open it through macOS
**System Settings → Privacy & Security → Open Anyway**. Verify the download
hash before overriding Gatekeeper; do not disable Gatekeeper globally.
Third-party source archives and notices accompany the DMG and are described
in [the component inventory](Documenti/PHASE_7_THIRD_PARTY.md). SNAPHU and
Triangle have noncommercial redistribution/use restrictions in their own
licence files. Linux remains experimental pending a real end-to-end PSI run.

## Previous release: PHASE v6.1.4

PHASE v6.1.4 fixes an upstream StaMPS Step 3 defect exposed by non-zero
`gamma_stdev_reject` and preserves two decimal places in the weeding standard
deviation field.

## StaMPS candidate-selection hotfix

- PHASE detects and repairs the known `sfprintf` typo in the locally installed
  `StaMPS/matlab/ps_select.m` before processing begins. The original is saved
  once as `ps_select.m.phase-original`.
- The failure affected only configurations with `gamma_stdev_reject > 0`; it
  was not caused by Sentinel-1 data, preprocessing output, or parameter type
  conversion.
- `weed_standard_dev` now supports and preserves up to two decimal places, so
  values such as `0.95` reach StaMPS unchanged.

## Previous v6.1.3 changes

PHASE v6.1.3 makes long Sentinel-1 ASF download queues recoverable and prevents
the preprocessing interface from remaining permanently busy after a failed
image or an optional inventory-refresh error.

## ASF downloader reliability

- A failed image no longer blocks the remaining queue. PHASE records the
  failure and continues with every subsequent selected acquisition.
- Each image is retried up to five times with exponential backoff and support
  for ASF `Retry-After` throttling responses.
- Earthdata authentication and the HTTPS session are refreshed between retries
  during long-running downloads.
- Completed ZIP files and resumable `.part` files are preserved.
- Failed or stopped transfers now expose a **Retry pending downloads** button;
  already completed files are detected and skipped automatically.
- Download manifest, progress, result and Python traceback are retained under
  `engine/downloadasf/last_download*` for diagnosis instead of being deleted.
- ZIP inventory and footprint-refresh failures can no longer interrupt transfer
  finalisation or leave the UI controls disabled.
- Queue progress reaches the end even when individual images fail, while the
  final result still reports every failed scene explicitly.

## Previous v6.1.2 changes

PHASE v6.1.2 fixes the compiled Windows installer's repository downloader.

## Installer hotfix

- Replaced the unreliable `Start-Process` wrapper with a .NET process runner
  that preserves the real exit code and captures Git/Robocopy diagnostics when
  compiled with PS2EXE.
- If anonymous `git clone` is rejected or interrupted by a proxy, credential
  manager, antivirus, or HTTP transport issue, the installer automatically
  downloads the identical public GitHub branch archive and continues.
- Repository acquisition still happens in local temporary storage before the
  completed files are copied to mapped, UNC, or SMB destinations.
- Timeouts still terminate the entire process tree, preventing orphaned Git
  processes.
- Existing archive-based installations can now be refreshed even though they
  intentionally do not contain a `.git` directory.

## Previous v6.1.1 changes

PHASE v6.1.1 fixes Windows installation on mapped and network drives and
includes the optional, traceable diagnostic export introduced in v6.1.

## Installer reliability fix

- Git repositories are cloned into a local temporary staging directory before
  being copied to the selected installation path. Git no longer performs
  checkout operations directly on mapped/UNC/SMB storage.
- Every Git and copy subprocess has a hard timeout. On timeout PHASE terminates
  the complete child process tree, including `git-remote-https.exe`, so closing
  the installer cannot leave orphaned Git processes behind.
- Repository downloads are shallow and non-interactive, reducing installation
  time and preventing hidden credential prompts.
- Completed installations can be refreshed from local staging without deleting
  untracked PHASE project data already present below the engine folder.
- Failed first-time copies remove their partial destination and local staging
  data before returning an actionable error.

PHASE v6.1 added an optional, traceable diagnostic export for the StaMPS
candidate-selection workflow while retaining the complete standalone PHASE 6
application suite introduced in v6.0.

## Historical PHASE 6 Windows installation notes (not PHASE 7 instructions)

**Windows users should download and run `install-phase.exe` attached to this
release. Do not clone the repository for a normal Windows installation.**

The installer creates and configures the complete PHASE working environment,
including StaMPS, TRAIN, the mandatory native Windows executables, Python,
MATLAB paths, and shortcuts for all three applications. A repository clone is
intended only for PHASE development and does not perform this setup.

After installation, launch the applications using:

- `PHASE Preprocessing.lnk`
- `PHASE StaMPS.lnk`
- `PHASE Model.lnk`

The editable MATLAB source remains available in the visible `engine` folder.

## New in v6.1

- Added **Export radar-grid diagnostics** to panel 11, Export, in PHASE StaMPS.
- Added a satellite-map figure of initial candidates coloured by amplitude
  dispersion `D_A`.
- Added a second satellite-map figure showing whether each initial candidate
  was rejected by `ps_select`, rejected during weeding, or survived patch-local
  weeding.
- Added a candidate-level CSV containing patch provenance, zero-based
  azimuth/range indices, coordinates, `D_A`, the effective threshold and the
  maximum processing stage reached.
- Added JSON metadata documenting grid meaning, geolocation source, merge
  resampling, class counts and grid decimation.
- Uses the original full-resolution SNAP `.lon`/`.lat` grids already referenced
  by `psclonlat.in`, with automatic byte-order and candidate-centre validation.
- Supports multiple StaMPS patches without incorrectly equating patch-local
  weeding survivors to the merged root `ps2` product.
- Reads the effective candidate threshold from the run's `selpsc.in` rather
  than relying on a possibly stale interface value.
- Retains an explicitly reported local interpolation fallback when original
  SNAP geolocation rasters are unavailable.

The displayed radar grid is the SLC/interferometric sampling grid. It must not
be interpreted as the physical SAR resolution or point-spread function.

## PHASE 6 application suite

- Three standalone, editable MATLAB applications with no runtime dependency on
  the former App Designer `.mlapp` files.
- Unified clean interface for preprocessing, StaMPS and geospatial modelling.
- Integrated Sentinel-1 search, download, stack update and progress monitoring.
- Interactive satellite maps for footprint inspection and polygon AOI drawing.
- In-app run monitoring, progress, elapsed time, ETA and hard-stop controls.
- Windows-native StaMPS/TRAIN discovery and automatic installation of required
  executables, including `snaphu.exe` and `triangle.exe`.
- Configurable StaMPS step range, temporal windows and scientific parameters.
- Improved geospatial modelling, temporal-only reporting, shapefile AOIs,
  GeoSPLINTER execution and robust interpolation of duplicate sample points.
- Former `.mlapp` applications archived under `legacy` for provenance only.

## Other platforms

Linux and macOS users, and developers who need the source tree, can use the
manual installation instructions in the repository README.
