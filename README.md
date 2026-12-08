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
| Windows 10/11 | `install-phase.exe` | Guided workflow tested |
| macOS Apple Silicon | `PHASE-7-macos-arm64.dmg` | Preprocessing and StaMPS PSI tested, including Step 8 and TRAIN `a_linear` |
| Linux x86_64 | `PHASE-7-linux-x86_64.AppImage` | Native build path prepared; end-to-end PSI not yet tested |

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
store that catalog in `04_LOGS` only when an import is performed. Details are
in the [project architecture](Documenti/PHASE_7_Architettura_Progetti.md).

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

- [PHASE user manual](PHASE_Manual.pdf) ([editable LaTeX source](Documenti/PHASE_Manual_LaTeX/main.tex))
- [Release notes](RELEASE_NOTES.md)
- [Installer and release preparation](installer/README.md)
- [Scientific export corrections](Documenti/PSI_EXPORT_CORRECTIONS.md)
- [Third-party components and source code](Documenti/PHASE_7_THIRD_PARTY.md)
- [Archived detailed PHASE 6 guide](Documenti/PHASE6_GUIDE.md)

The standalone PHASE 6 applications are no longer part of the repository;
they remain available in the git history and in the PHASE 6 releases.

## Code layout

| Path | Contents |
| --- | --- |
| `PHASE_Hub.m` | Entry point: the hub window that hosts every module |
| `PHASE_Preprocessing.m`, `PHASE_Preprocessing/PHASE_StaMPS.m`, `PHASE_Model.m` | Open one module on its own (diagnosis) |
| `+phase_hub`, `+phase_project` | Hub window; project folders, versions, runtime paths, UI staging |
| `PHASE_Preprocessing/+phase_preprocessing` | Module 1a: SAR download and SNAP preprocessing |
| `PHASE_Preprocessing/+phase_stamps` | Module 1b: StaMPS PSI processing and export |
| `+phase_model` | Module 2: Displacement Modeling application and engine |
| `+phase_model_science`, `+phase_model_custom` | Model options and residual fields; user-defined models |
| `science/` | Spatio-temporal model engines (`STmodel_*`), covariance estimation, geoSplinter wrappers |
| `phase_shared_ui/`, `*_ui/` | HTML/JavaScript interfaces; `phase_shared_ui` holds the map scripts used by all modules |
| `PHASE_Preprocessing/snap2stamps/` | SNAP graphs and Python processing steps |
| `pythonScripts/`, `downloadasf/` | Excel report, map tiles, ASF search and downloads |
| `geoSplinter/` | geoSplinter executables per platform |
| `Extra/NaturalEarth/` | Country borders for the Model maps |
| `installer/`, `phase_update.py` | Installers, release packaging and the in-app updater |
| `tests/`, `tools/` | Automated tests; diagnostics and paper benchmarks |

Coding conventions are in [Documenti/CODE_STYLE.md](Documenti/CODE_STYLE.md).
