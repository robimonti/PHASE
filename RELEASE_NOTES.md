# PHASE v7.6.5

- **Spatial covariance step.** The automatic distance step of the 2D spatio-temporal collocation (STC) model is now computed from the distances between points. It was computed from the map coordinates, so the spatial correlation length was not estimated.
- **Exact and faster collocation.** The automatic STC models solve the same equations with much less memory.
- **Update stack.** A guided page adds new Sentinel-1 images to a processed stack and shows what is fixed, what can change and what to run next.
- **Stack updates with LIA** no longer stop with a missing raster band.
- **Remaining time and SNAP errors.** Preprocessing shows a realistic time range, and explains failed products and what to do.
- **Two adjacent Sentinel-1 frames** can be downloaded together and are joined before processing. Checked so far with simulated products only.
- **DEM-error-only export (v-d)** of the StaMPS time series.

**Repeat 2D STC models run with the automatic distance step.** Displacements change little, but the standard deviations of earlier versions were too small in our tests. Models with a manual step, 1D models and custom models do not need to be repeated.

Existing projects are supported. Select **Check for updates** in the hub or download the installer for your platform. The macOS installer targets Apple Silicon and is ad-hoc signed. MATLAB and ESA SNAP are external prerequisites.
