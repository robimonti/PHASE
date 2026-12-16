# PHASE v7.5.0

More control over the tropospheric correction of PHASE StaMPS (TRAIN), a way to check what it removed, and an optional new provider: ERA5.

- **Changed processing sequence (every TRAIN run).** PHASE now unwraps first without correction, prepares the correction from that unwrapped phase, then runs Step 7 and Steps 6 to the last step with the correction as configured. Unwrapping, SCLA, SCN and correction files of earlier runs are deleted before the first unwrapping, so a rerun never reuses a correction computed with other settings. Rerun results can differ slightly from v7.4.
- **Estimation and evaluation areas.** In **Atmospheric correction**, draw on the map the known stable area used to fit the linear height–phase correction, and a separate stable area used only to evaluate it. Neither changes the displacement reference. Without an estimation area the whole AOI is used, as before, and PHASE warns that height-correlated deformation may be removed.
- **Check what the correction did.** After a TRAIN run the page shows, per acquisition and per PS, the displacement before and after the correction and the removed component, with metrics on the evaluation area: dispersion, correlation and slope with height (mm/km), and the change of velocity and annual amplitude of each PS. These are diagnostics, not proof that real deformation was kept. **Export assessment** writes tables, figures and the full comparison to the run's exports.
- **Controlled comparison (optional, off by default).** When on, a run started at Step 5 or earlier keeps a copy of the Step 5 inputs; **Build correction-off comparison** then reprocesses them without correction in a separate branch, so before and after differ only by the correction. It takes extra time and disk space.
- **ERA5 (optional).** A third method computes the tropospheric delay of each PS from ERA5 pressure-level data (Copernicus CDS, PyAPS), at the acquisition time. It needs a free CDS account, the acceptance of the ERA5 pressure-level licence and a CDS API key. The **ERA5 access** card guides the setup: paste the key and choose **Verify and save**; the page shows each stage as it runs (installing the ERA5 Python packages the first time, checking the key with CDS, saving it) and then the outcome. The key is kept in your user profile, never in projects, exports or logs, and ERA5 files are cached per user.
- **TRAIN linear fit on a stable area fixed.** With a stable area, the TRAIN linear estimator fitted the PS outside the area instead of those inside. PHASE corrects the TRAIN copy it installs (the original file is kept).
- **A cleaner interface.** All modules share one design: a run monitor with stages and times, a project home with recent projects and AOI thumbnails, TS Points as a page with the series of the listed points, their mean and spread, a chart cursor and rate histograms, and a gallery of PHASE Model result figures.

Update PHASE from the hub (**Check for updates**), close MATLAB and relaunch from the application shortcut. Confirm **v7.5.0**. Installations older than v7.2.9 need a fresh installation because of the reorganized engine layout. Keep projects outside the installation folder.


## Manual and platform scope

The updated English manual includes current hub/module screenshots, ERA5 access, assessment guidance and the earlier covariance/uncertainty corrections. The editable LaTeX source is attached separately. Local test scripts, datasets and credentials are not distributed.

For a new installation, download the installer assets below. Do not clone the repository or use **Code → Download ZIP** as an installer.

MATLAB and ESA SNAP remain external prerequisites. The macOS Apple Silicon DMG includes the pinned native StaMPS/TRAIN runtime; it is ad-hoc signed, not Apple-notarized. Use **System Settings → Privacy & Security → Open Anyway** if Gatekeeper blocks the verified official installer. Linux has automated build/runtime checks; no new real-data end-to-end Linux PSI acceptance test is claimed. Numerical and synthetic regressions do not establish atmospheric accuracy on every field dataset: inspect the removed component and independent evaluation areas.
