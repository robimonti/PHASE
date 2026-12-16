# PHASE

**Persistent Scatterer Highly Automated Suite for Environmental Monitoring**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19605360.svg)](https://doi.org/10.5281/zenodo.19605360)
[![Latest release](https://img.shields.io/github/v/release/robimonti/PHASE)](https://github.com/robimonti/PHASE/releases/latest)

PHASE is a MATLAB-based application for InSAR persistent-scatterer processing
and displacement analysis. Its unified hub brings **Preprocessing**, **StaMPS
PSI** and **Displacement Modeling** into one window.

> [!IMPORTANT]
> Install from [GitHub Releases](https://github.com/robimonti/PHASE/releases).
> Do not use **Code → Download ZIP** as an installer. The macOS installer is not Apple Developer-ID
> signed or notarized; see the opening instructions below. Linux remains
> experimental until a complete PSI run is tested there.

## Install

Download the installer matching your OS and version from
[GitHub Releases](https://github.com/robimonti/PHASE/releases):

| OS | PHASE 7 installer | Validation status |
| --- | --- | --- |
| Windows 10/11 | `PHASE-Installer-<version>-windows-x64.exe` | Guided workflow tested |
| macOS Apple Silicon | `PHASE-Installer-<version>-macos-arm64.dmg` | Preprocessing and StaMPS PSI tested, including Step 8 and TRAIN `a_linear` |
| Linux x86_64 | `PHASE-Installer-<version>-linux-x86_64.AppImage` | Native build path prepared; end-to-end PSI not yet tested |

Apple Intel is outside the supported scope. MATLAB and ESA SNAP are external
prerequisites. The Linux installer also needs a C++ build toolchain, CMake,
`snaphu`, `gawk`, `csh`, and `zenity` or `kdialog`; it builds the pinned StaMPS
and TRAIN forks locally. See [installation requirements](installer/README.md).

On macOS, open the downloaded DMG and copy/open **PHASE Installer.app**. If
macOS blocks this unsigned app, try to open it once, then use **System Settings
→ Privacy & Security → Open Anyway** and confirm **Open**. Only do this for
an asset downloaded from the PHASE GitHub release; verify its published
SHA-256 first. Do not disable Gatekeeper globally. The unsigned DMG is a
trade-off made to avoid a paid Apple Developer membership, not a notarized
package. The third-party source archives and license notices are supplied
with the DMG and release downloads.

The bundled StaMPS PSI runtime also contains ten separate command-line
executables (including `snaphu`, `triangle` and the `ps*` helpers). Because the
DMG is not notarized, macOS may ask you to approve several of them on the first
PSI run. The installer offers an **optional, unchecked** trust control: after
verifying the pinned runtime and each executable's SHA-256, it removes the
quarantine attribute only from those ten bundled PHASE tools. This does not
disable Gatekeeper for other software. If you leave it off, confirm each
expected tool under the PHASE installation via **Privacy & Security → Open
Anyway**; never approve an unfamiliar name or location. See [Apple's guidance](https://support.apple.com/guide/mac-help/open-an-app-by-overriding-security-settings-mh40617/mac).

Install PHASE once per computer, then create as many projects as needed in
folders of your choice. The hub is available as **PHASE** on Windows,
`~/Applications/PHASE.app` on macOS, and in the application menu on Linux.

## Project folders

New projects have four top-level folders:

```text
Project/
  01_INPUT/                 Optional SAR archive and AOI files
  02_PROCESSING_INTERNAL/   PHASE working files — do not edit during a run
  03_RESULTS/               Final PSI series, modeling, figures, GIS, reports
  04_LOGS/                  Run logs and optional legacy-import catalog
```

Project files stay separate from the installed PHASE engine. Older PHASE 7
projects keep their original folder names; PHASE does not rename paths that
existing processing state may reference. The former `IMPORTED_RESULTS` folder
only held a catalog of results imported from legacy workspaces; new projects
store that catalog in `04_LOGS` only when an import is performed.

## Updates

**Check for updates** in the hub downloads and verifies a compatible stable
v7 engine from GitHub. Close PHASE and launch it again from the installed
shortcut to apply the update. Project folders and installed StaMPS/TRAIN
runtimes are left untouched. The previous engine is retained as a backup.

## Science and documentation

PHASE supports Sentinel-1 and COSMO-SkyMed processing. The PSI workflow uses
[ESA SNAP](https://step.esa.int/main/download/snap-download/) and
[StaMPS](https://github.com/pyccino/StaMPS), with optional
[TRAIN](https://github.com/pyccino/TRAIN) atmospheric correction. An
end-to-end software run establishes operational compatibility, not scientific
accuracy for every dataset; users should inspect warnings and validate
deformation estimates against independent observations where possible.

- [PHASE user manual](PHASE_Manual.pdf)
- [Release notes](RELEASE_NOTES.md) and [changelog](CHANGELOG.md)
- [Installers](installer/README.md)
- [Third-party components and source code](THIRD_PARTY.md)

The standalone PHASE 6 applications are no longer part of the repository;
they remain available in the git history and in the PHASE 6 releases.

## Code layout

| Path | Contents |
| --- | --- |
| `PHASE_Hub.m` | Entry point: the hub window that hosts every module |
| `phase_update.py` | In-app updater (called by the launchers before MATLAB starts) |
| `matlab/` | All MATLAB code; `PHASE_Preprocessing.m`, `PHASE_StaMPS.m` and `PHASE_Model.m` open one module on its own |
| `matlab/+phase_hub`, `matlab/+phase_project` | Hub window; project folders, versions, runtime paths, UI staging |
| `matlab/+phase_preprocessing` | Module 1a: SAR download and SNAP preprocessing |
| `matlab/+phase_stamps` | Module 1b: StaMPS PSI processing and export |
| `matlab/+phase_model`, `+phase_model_science`, `+phase_model_custom` | Module 2: Displacement Modeling, residual fields, user-defined models |
| `matlab/science/` | Spatio-temporal model engines (`STmodel_*`), covariance estimation, geoSplinter wrappers |
| `matlab/tools/` | StaMPS diagnostics and export repair, callable from the MATLAB prompt |
| `ui/` | HTML/JavaScript interfaces: `hub/`, `preprocessing/`, `stamps/`, `model/`, shared map scripts in `shared/`, logos in `images/` |
| `python/snap2stamps/` | SNAP graphs, Python processing steps and their Java helpers |
| `python/scripts/`, `python/downloadasf/` | Excel report, map tiles, ASF search and downloads |
| `python/tools/` | SRTM pre-cache and SNAP version checks used by the export step |
| `bin/geoSplinter/` | geoSplinter executables per platform |
| `data/NaturalEarth/` | Country borders for the Model maps |
| `installer/` | Installers for Windows, macOS and Linux, and release packaging |
| `paper/` | Scripts that reproduce the validation results of the PHASE paper (not installed) |

The MATLAB packages (`+` folders) are found through the `matlab/` folder,
which `PHASE_Hub` adds to the MATLAB path. Every module keeps its data in the
project folder; the installation is read-only at run time.

### Atmospheric correction and assessment (v7.5 development)

The PSI **Atmospheric correction** page provides Linear height–phase, GACOS
and optional ERA5 (CDS / PyAPS). The linear method can be fitted on an
externally known stable polygon, with a separate stable evaluation polygon.
Neither polygon changes the displacement reference. The two areas must not
share PS. Leaving the estimation polygon empty retains the whole-AOI linear
fit; leaving evaluation empty reports insufficient evidence.

Every TRAIN run now unwraps first without correction (Step 6 with
`subtr_tropo = n`), prepares the correction from that unwrapped phase, then
runs Step 7 and Steps 6 to the last step with the configured setting. The
unwrapping, SCLA, SCN and `tca` files of earlier runs are deleted before the
first unwrapping, so a rerun never reuses a correction computed with other
settings. Results of reruns can therefore differ slightly from v7.4.

**Keep a controlled comparison** is off by default. When on, a run starting
at Step 5 or earlier saves merged inputs before unwrapping. **Build correction-off comparison**
processes a separate branch from those inputs without TRAIN. The original
run, export and selected PS are preserved. Before that branch is built, the
page explicitly labels its comparison as export subtraction only: its
standard series shares the correction-on processing history. Step 8 remains
a separate SCN filter and is not included in the atmosphere subtraction.

The map and PS time series show before/after, the actual export subtraction,
and total pipeline change separately. Evaluation dispersion, height
correlation, slope with height (mm/km) and changes in velocities/annual
amplitudes are diagnostics, not proof of physical correctness or one-sigma
uncertainties. The slope matters when the remaining height signal is small:
a correlation can stay high while only a fraction of a millimetre per
kilometre is left.

**Export assessment** writes full-resolution arrays, per-acquisition metrics
and provenance under `EXPORT/files/atmosphere`; editable FIG and PNG plots
go under `EXPORT/figures`. These products are also copied into the project's
exports. Runtime checkpoints remain in the processing dataset.

ERA5 requires a CDS account, acceptance of the ERA5 pressure-level licence,
and a CDS API key. Its Python packages (PyAPS 0.3.7, CDS API, NetCDF4, SciPy)
are not installed with PHASE: they are installed in the PHASE Python the first
time an API key is verified or tested, or an ERA5 run starts. Use the **ERA5
access** card in the Atmospheric correction page: paste the API key, then
**Verify and save**. The card shows each stage as it runs (Python packages,
check with CDS, save) with its time and the latest pip line, then the outcome.
The key is checked with CDS before anything is saved; **Test connection**
rechecks a saved key without a weather download. The licence link opens the
CDS page for manual acceptance. PHASE stores the key outside projects in
`~/.phase/cds.json` (Windows DPAPI encryption; user-only permissions on
macOS/Linux). Existing `~/.cdsapirc` or CDSAPI environment settings are still
supported when no PHASE key is saved; the standard file configuration is
`url: https://cds.climate.copernicus.eu/api` and `key: <your API key>`.
Do not put credentials in the project. PHASE caches verified pressure-level
NetCDF files per user, interpolates the two UTC hours around each acquisition,
and records the source of each acquisition time. If per-date SNAP metadata
is unavailable, the configured satellite UTC is used and explicitly reported.
Missing weather data, geometry or coverage stops ERA5; no zero-valued
correction or automatic provider fallback is substituted. ERA5's 0.25-degree
weather grid does not resolve village-scale turbulence simply by resampling.

Stable-area selection remains scientifically important: height-correlated
deformation within the linear fit area is not identifiable from stratified
atmosphere by phase–height regression alone.
