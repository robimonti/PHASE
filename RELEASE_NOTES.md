# PHASE v7.6.2

- **Multi-track projects.** The hub follows the active track from the SNAP stack to its PSI dataset and latest displacement export. The run monitor offers a button to move to the next module. Model inputs with calendar dates set the reference date automatically.
- **AOI and grid.** Preprocessing can copy the bounds of another project or track. Modeling preserves drawn polygons, records the effective AOI with each output, checks imported coverage and reports differences when combining models.
- **Geometry and uncertainty.** Dataset names use SNAP's PASS attribute. Terrain-screening diagnostics identify the product and radar-grid offset. Combine accepts spatial DET and STC models and prompts for the antenna look side when needed. Small native STC output grids reuse the whitened targets already computed by the engine.
- **Model settings and results.** Parameter information buttons explain the controls. The final settings page can start the run. Results include animated GIFs when enabled.

Existing projects and previously saved covariance factors are supported. Select **Check for updates** in the hub or download the installer for your platform. The macOS installer targets Apple Silicon and is ad-hoc signed. MATLAB and ESA SNAP are external prerequisites.

**Combine geometries** shows the orbit, heading, model type, period, node count and date of each run. A shared period under 60 days produces a velocity warning if at least two common epochs fit. Reports identify each model’s reference area and document the scope of the formal standard deviations.
