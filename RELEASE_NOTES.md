# PHASE v7.6.0

Ascending and descending datasets of the same area can now be combined into east-west and vertical displacement, and one project can hold several SAR tracks. The wrapped phase export is corrected and exports name their columns. The other scientific processing is unchanged.

- **Several SAR tracks in one project.** Preprocessing has a track menu and **Add track…**. Each track (orbit or sensor) has its own image stack and settings, and StaMPS datasets record their track. Existing projects open unchanged: their stack becomes the first track.
- **Line-of-sight geometry in the exports.** StaMPS PSI writes `<export>_geometry.csv` (incidence, heading and line-of-sight vector of each PS). Displacement Modeling carries the geometry into its results, its shapefile and its report.
- **Combine geometries.** A new Displacement Modeling page combines models of the same area from different orbits or sensors into east-west and vertical displacement, and north-south too when the geometries resolve it. Before combining, it checks the nodes, the common period, that the geometries are distinct and that the reference area is the same. Results are series PHASE Model can read, plus GeoTIFFs and a quality table.
- **Conservative uncertainties.** The standard deviations of combined series are upper bounds: the models do not yet provide the covariance between epochs. A common reference area is required for combining, unless explicitly accepted. Left-looking acquisitions (COSMO-SkyMed, NISAR) are recognised from the SNAP metadata.
- **Same nodes for both models.** **Use the AOI and grid of another project** copies the AOI and the grid of another project, so the ascending and descending models share their nodes.
- **Named export columns.** PSI CSV/XLSX files start with `point, lon, lat, velocity_mm_per_year` and the date of each epoch, instead of `Var1…`. Row 2 still holds the epochs in days, so older PHASE Model workflows read them unchanged.
- **Quantity labels.** Displacement Modeling figures and reports name the modelled quantity: vertical, east-west or north-south displacement, not always "LOS".
- **Wrapped phase export corrected.** The master acquisition is now 0, and the phase is referenced to the reference area of the displacement export. Before, the master column held a meaningless phase, and every interferogram kept a phase common to the whole scene. Re-export wrapped phase made with earlier versions. The centre and radius fields are now labelled as a selection of PS, and PHASE Model refuses `_phW` files.
- **Atmospheric assessment tables.** Dates and PS numbers replace MATLAB date numbers; the values are unchanged.
- **Descending datasets** are named `DSC_…`. Existing `DES_` and `DESC_` folders are still recognised.

**Updating from 7.5.2:** use **Check for updates**, then **Restart and install**. PHASE saves its settings, restarts and reopens the project; confirm **v7.6.0**. From 7.5.1 or earlier, download with Check for updates, close MATLAB and reopen PHASE from its shortcut. Existing displacement exports and models stay valid. Only wrapped phase exports need to be made again.

For a new installation use the versioned installer assets below. Do not clone the repository or use **Code → Download ZIP** as an installer. MATLAB and ESA SNAP remain external prerequisites. Projects must stay outside the installation. Installations older than 7.2.9 need a fresh installation because of the engine layout change.

The macOS Apple Silicon DMG includes the pinned native StaMPS/TRAIN runtime. It is ad-hoc signed, not Apple-notarized; use **System Settings → Privacy & Security → Open Anyway** if Gatekeeper blocks the verified official installer. Linux has automated build/runtime checks, without a new full real-data PSI acceptance claim.
