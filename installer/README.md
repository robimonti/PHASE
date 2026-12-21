# PHASE installer

> **PHASE 7:** The Windows and macOS Apple Silicon versions have completed guided tests. Linux has automated installer and native runtime builds. A Linux PSI run with real data is still pending. The public macOS DMG is ad hoc signed and has no Apple notarization.

## Install the PHASE 7 hub

One installation serves multiple projects. The hub creates and opens project folders that hold their own data and outputs. The MATLAB engine remains in the installation. Install MATLAB and ESA SNAP and set up any required licenses first. PSI requires StaMPS and TRAIN. The macOS DMG can include prebuilt arm64 runtimes. The Linux AppImage downloads tested fork revisions and builds the native binaries locally.

### macOS Apple Silicon and Linux

Python 3.10+ and `git` are required for downloading from GitHub. From a development checkout, use `--source` to install the local code, including unpublished changes.

```bash
# macOS Apple Silicon
./installer/install-phase-macos.command --source "$PWD" \
  --matlab /Applications/MATLAB_R2026a.app/bin/matlab \
  --gpt /Applications/esa-snap/bin/gpt

# Linux: substitute the two paths for your installation.
./installer/install-phase-linux.sh --source "$PWD" \
  --matlab /path/to/matlab/bin/matlab --gpt /path/to/esa-snap/bin/gpt
```

With no `--source`, the script clones the `main` branch from GitHub, which must already contain the hub. Use `--dry-run` to inspect destinations and dependencies before writing files. Use `--stamps /path/to/StaMPS` and `--train /path/to/TRAIN` to include prepared runtimes, and `--python` to select the interpreter for the isolated environment. The `--skip-python-deps` flag is for development and testing and skips the Python libraries needed for processing.

The default location is `~/Library/Application Support/PHASE` on macOS and `~/.local/share/PHASE` on Linux. Use `--prefix` to select another user directory. The script copies the runtime, creates a Python environment, and installs dependencies including `openpyxl`, `requests`, `asf_search`, and `shapely`. On macOS it creates `~/Applications/PHASE.app`. On Linux it creates an application menu launcher and uses `~/.local/bin/phase` when that path is available. Both start `<prefix>/launch-phase.sh`. Upgrades keep previous components in `<prefix>/backups/` and leave project folders intact. If a `PHASE.app` or `phase.desktop` shortcut already belongs to an unmanaged installation, the installer preserves it and shows the direct launcher.

The macOS installer supports Apple Silicon. Linux requires `git`, `cmake` 3.20+, `ctest`, a C++ compiler, `snaphu`, `gawk`, `csh`, and either `zenity` or `kdialog`, in addition to MATLAB, SNAP and Python. The AppImage prepares StaMPS and TRAIN automatically. The pinned revisions are StaMPS `7cabf05eddf8ebe8694e5346fe0f9d48aaef4962` and TRAIN `6d0273ae67d2a9f07a696b6a14298ef2c31607d8`. A full PSI pipeline test on Linux remains pending.

#### PSI runtime on macOS Apple Silicon

The PHASE build of `pyccino/StaMPS` has seven arm64 binaries and passes its seven CTest tests. The trial runtime also includes arm64 builds of SNAPHU, Triangle and GNU awk. The Unix launcher sets `STAMPS`, `APS_toolbox`, and the paths for MATLAB and the native tools. The installer configures upstream files with the actual local paths. StaMPS preparation reports errors when a prerequisite or processing step fails, including for projects in paths containing spaces.

Prepare a trial runtime before bundling it into the DMG.

```bash
brew install cmake
git clone https://github.com/pyccino/StaMPS.git /path/to/StaMPS-source
git clone https://github.com/pyccino/TRAIN.git /path/to/TRAIN-source
git -C /path/to/StaMPS-source checkout 7cabf05eddf8ebe8694e5346fe0f9d48aaef4962
git -C /path/to/TRAIN-source checkout 6d0273ae67d2a9f07a696b6a14298ef2c31607d8
python3 installer/prepare-macos-runtime.py \
  --stamps-source /path/to/StaMPS-source \
  --train-source /path/to/TRAIN-source \
  --snaphu /path/to/arm64/snaphu \
  --triangle /path/to/arm64/triangle \
  --gawk /path/to/arm64/gawk \
  --output /path/to/phase-macos-runtime
./installer/install-phase-macos.command --source "$PWD" \
  --stamps /path/to/phase-macos-runtime/StaMPS \
  --train /path/to/phase-macos-runtime/TRAIN
```

Obtain SNAPHU, Shewchuk's Triangle and GNU awk from their respective projects and compile for arm64. The Homebrew package named `triangle` supplies a different program. The public DMG requires the corresponding sources and license notices. [Stanford SNAPHU](https://web.stanford.edu/group/radar/softwareandlinks/sw/snaphu/) · [CMU Triangle](https://www.cs.cmu.edu/~quake/triangle.html) · [GNU awk](https://www.gnu.org/software/gawk/) · [Third-party notices](../THIRD_PARTY.md)

Build a local preview with the prepared runtime.

```bash
python3 installer/build-macos-dmg.py \
  --runtime /path/to/phase-macos-runtime \
  --output /path/to/folder/
```

The wizard states whether the DMG contains the PHASE engine alone or also installs StaMPS and TRAIN. With `--runtime`, the wizard installs both runtimes without asking for their locations. The macOS PSI pipeline has been tested. A build from an official tag requires the exact GNU awk 5.4.0 and SNAPHU 2.0.7 source archives via `--gawk-source` and `--snaphu-source`.

### Graphical installers

- **Asset names.** Released installers use `PHASE-Installer-<tag>-<system>-<architecture>.<extension>`, for example `PHASE-Installer-v7.6.3-windows-x64.exe`, `PHASE-Installer-v7.6.3-macos-arm64.dmg`, and `PHASE-Installer-v7.6.3-linux-x86_64.AppImage`. CI names the EXE and AppImage. The macOS builder uses this name when `--output` specifies a directory or is omitted. For a tagged build it requires the matching filename.
- **Windows.** Compile `install-phase.exe` on Windows with `compile-to-exe.ps1`. The wizard downloads supported Windows dependencies and creates `PHASE.lnk` on the desktop and in the installed folder using the converted `PHASE.ico` logo. MATLAB and its license are external prerequisites. The PHASE 7 wizard has been tested on Windows. Verify the installer for the release tag before publishing. The **Build PHASE 7 Windows test installer** workflow embeds the selected development branch in a test EXE. The GitHub artifact ZIP contains the EXE, which users can run directly.
- **Installer logos.** The EXE and DMG use `installer/installer-logo.png`, a cropped 720 px image without EXIF or a color profile. Linux window icons use `installer/installer-icon.png` (256 px). Regenerate both if `ui/images/PHASE_logo.png` changes. WPF may fail to display the original PNG with EXIF metadata.
- **macOS Apple Silicon.** Build with `python3 installer/build-macos-dmg.py --output /path/to/folder/`. The DMG contains a seven-step SwiftUI wizard and the PHASE engine. It creates `~/Applications/PHASE.app` with the PHASE icon. MATLAB, SNAP and Python 3.10+ with `venv` are external prerequisites. The build host needs Xcode's Swift toolchain. Use `--sign-identity` and `--notary-profile` with configured Apple Developer ID credentials for a signed and notarized distribution. When Gatekeeper blocks the public DMG, use **System Settings → Privacy & Security → Open Anyway** after the first blocked launch. Keep Gatekeeper enabled. The bundled StaMPS runtime contains ten separate executables, including `snaphu`, `triangle`, `gawk`, and seven helpers. The installer offers an opt-in to authorize those tools after verifying their SHA-256 hashes. The opt-in is off by default. macOS may ask for individual approval on the first PSI run.
- **Linux.** Build on Linux x86_64 or aarch64 with `appimagetool` using `python3 installer/build-linux-appimage.py --output /path/PHASE-Installer-<tag>-linux-x86_64.AppImage`. It presents a `zenity` or `kdialog` interface and installs the engine in the user profile. It requires Python 3 with `venv`, MATLAB, SNAP and the native dependencies above. The installer prepares StaMPS and TRAIN. A guided Linux installer and PSI pipeline test remains pending.

The macOS and Linux packages carry the PHASE code from build time. GitHub release assets use the corresponding tag.

Before creating a release tag, set the `version` in the root `CITATION.cff`
to the release number and validate it with `cffconvert --validate`.
Keep the concept DOI in the citation file. Once Zenodo archives the release,
use the version DOI when citing that specific release. [Zenodo citation file documentation](https://help.zenodo.org/docs/vcs/describe-software/citation-file/)

On macOS, Windows and Linux, PHASE limits the cache and parallelism when starting SNAP GPT based on available RAM and the configured Java heap. For example, on an 8 GB Mac with a 5 GB GPT heap, `-c 26G -q 8` becomes `-c 512M -q 2 -x`. The effective settings appear in the Run monitor. After a memory error at Step 3, keep the outputs of Steps 1–2 and resume with **First preprocessing step = 3**. On a machine with 8 GB of RAM, pipeline completion also depends on the acquisition and AOI sizes.

### Update from the hub

**Check for updates** queries the latest stable GitHub release of `robimonti/PHASE`. It requires a v7 `phase7-engine.zip` asset and its SHA-256 checksum. The hub downloads, verifies and stages the archive. The launcher applies it before loading MATLAB at the next startup. This keeps the previous engine in `backups` and preserves StaMPS, TRAIN, the installed configuration and external projects. To apply a staged update manually, close MATLAB and launch PHASE from the installed shortcut.

To build the engine asset from a release checkout, run the following command.

```bash
python3 installer/build-update-package.py --tag v7.6.3 \
  --output /path/outside/repository/phase7-engine.zip
```

The builder requires a clean checkout at the exact tag. Use `--dev-build` for local tests. Attach the archive to the GitHub release with the matching tag. It contains the PHASE engine. StaMPS, TRAIN, MATLAB, SNAP and project data are external to this package. If a release adds external dependencies, update the installer and document them in the release notes.

### Windows

The PowerShell wizard detects and sets up supported dependencies, offers `%LOCALAPPDATA%\Programs\PHASE` as the destination, and creates a single `PHASE.lnk` shortcut for the hub. Existing shortcuts from earlier installations may still be present. The EXE build and guided wizard tests require Windows.

## Windows installer and packaging

The WPF wizard detects MATLAB, installs SNAP and Python 3.11+ as needed, clones PHASE, StaMPS and TRAIN, verifies the Triangle and SNAPHU binaries, and configures `MATLAB_EXE`, `python.txt`, and the MATLAB path. It clones `main` by default. Use `-PhaseBranch` to select another branch.

| File | Purpose |
|---|---|
| `install-phase.ps1` | Runnable PowerShell source with inline WPF XAML. |
| `compile-to-exe.ps1` | Builds the installer EXE with PS2EXE. |
| `README.md` | Installer and packaging instructions. |

### Run from source

```powershell
# Enable local scripts once:
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned -Force

# Start the wizard:
powershell -ExecutionPolicy Bypass -File install-phase.ps1
```

For diagnostic probes without opening the GUI, run the following command. It prints the results for MATLAB, SNAP, Python and Git and exits with code 0.

```powershell
powershell -ExecutionPolicy Bypass -File install-phase.ps1 -DryRun
```

### Distribute the Windows installer

1. Install PS2EXE and build the EXE.

   ```powershell
   Install-Module -Name ps2exe -Scope CurrentUser -Force
   powershell -ExecutionPolicy Bypass -File compile-to-exe.ps1
   ```

   The build writes `install-phase.exe` next to the script.

2. To include SNAP, put its installer in `.\installers\esa-snap_sentinel_windows-13.0.0.exe` next to the PHASE executable. Package both in one ZIP.

   ```text
   phase-installer-v7.6.3\
   ├── install-phase.exe
   └── installers\
       └── esa-snap_sentinel_windows-13.0.0.exe               # ~500 MB
   ```

   ```powershell
   Compress-Archive -Path phase-installer-v7.6.3 -DestinationPath phase-installer-v7.6.3.zip
   ```

   The user extracts the ZIP and opens `install-phase.exe`.

3. SmartScreen may show **Windows protected your PC** on the first launch of an unsigned EXE. **More info → Run anyway** applies to that file and user. A code-signing certificate can avoid this prompt. Commercial certificates are available, and eligible open-source projects can use SignPath.

### Windows installer architecture

```text
install-phase.ps1
├─ Constants                 Repository URLs, branch and Python version
├─ Detection helpers
│   ├─ Find-Matlab           Program Files, HKLM MathWorks registry and PATH
│   ├─ Find-Snap             C:\Program Files\esa-snap*\bin\gpt.exe and PATH
│   ├─ Find-Python           py launcher for minor versions 11–20, excludes \WindowsApps\
│   └─ Find-Git              Get-Command and standard paths
├─ Action helpers
│   ├─ Get-RemoteFile        HTTP download with progress callback
│   ├─ Install-PythonSilent  Runs python-3.11.9-amd64.exe /quiet
│   ├─ Invoke-SnapInstaller  Runs esa-snap_sentinel_windows-13.0.0.exe
│   ├─ Invoke-GitClone       Clones the specified branch with progress reporting
│   ├─ Invoke-MatlabSavePath  Runs addpath and savepath in matlab.exe -batch
│   ├─ Invoke-StampsBinariesDownload  Downloads nine required Windows executables
│   ├─ Set-MatlabEnvVar      Sets MATLAB_EXE at user scope
│   └─ Set-PhasePythonConfig  Writes %APPDATA%\PHASE\python.txt
├─ WPF XAML                  Welcome, MATLAB, SNAP, Python, Destination, Installation, Finish
├─ Event handlers            Button actions and field validation
└─ Invoke-FullSetup          Runs when the user starts installation on page 6
```

### Wizard steps

1. **Welcome.** Shows the PHASE logo and an introduction.
2. **MATLAB.** Searches Program Files, the HKLM MathWorks registry and PATH. Use **Browse…** to select a valid executable. Follow the MathWorks link if MATLAB is missing.
3. **SNAP.** Looks for `C:\Program Files\esa-snap*\bin\gpt.exe`. The installer can start SNAP setup if SNAP is missing.
4. **Python.** Searches `py -3.X` for X=11 through 20, skipping `\WindowsApps\`. If needed, downloads Python and installs it at user scope with `/quiet InstallAllUsers=0 PrependPath=1`. The wizard then installs the Python dependencies.
5. **Destination.** Defaults to `%LOCALAPPDATA%\Programs\PHASE`. The wizard checks write access and ASCII paths and displays a warning for OneDrive.
6. **Installation.** Clones PHASE, StaMPS and TRAIN, verifies the nine native StaMPS executables, sets `MATLAB_EXE`, writes `%APPDATA%\PHASE\python.txt`, runs `matlab.exe -batch` to save paths, and removes development files from the runtime. Missing required binaries stop installation.
7. **Finish.** Shows the result and offers to open the PHASE folder or the installation log.

The application folder contains `PHASE.lnk` and the `engine` folder. All three modules open in the hub. Standalone launchers are available in the engine for compatibility.

### Automatically configured paths

| Setting | Location | Value |
|---|---|---|
| `MATLAB_EXE` (user environment variable) | Registry through `setx` | Path to `matlab.exe` |
| StaMPS Python override | `%APPDATA%\PHASE\python.txt` | Path to `python.exe`, read by `mt_prep_snap.bat` |
| Persistent MATLAB path (`pathdef.m`) | `matlab.exe -batch savepath` | `StaMPS\matlab`, `StaMPS\matlab_compat`, and `TRAIN\matlab` |

The hub shortcut launches MATLAB, adds the engine to the search path and runs the hub entry point immediately.

### Known requirements

1. Install and license MATLAB separately. The wizard detects and configures it.
2. If silent SNAP installation fails, follow the prompts in the ESA installer.
3. If Git is missing, the wizard installs Portable Git in the user profile.
4. See the SmartScreen instructions above for unsigned Windows executables.
5. `matlab.exe -batch savepath` requires an active MATLAB license. If it fails, installation logs a warning and continues. Configure the MATLAB paths on the first run if necessary.
6. Build the final EXE on Windows with Windows PowerShell and `compile-to-exe.ps1`.

### Uninstall

Remove the application folder, user environment variable and PHASE configuration. The installer does not create an uninstaller.

```powershell
# 1. Remove the PHASE installation directory.
Remove-Item -Recurse -Force "$env:LOCALAPPDATA\Programs\PHASE"

# 2. Remove the MATLAB_EXE user variable.
[Environment]::SetEnvironmentVariable('MATLAB_EXE', $null, 'User')

# 3. Remove the PHASE configuration directory.
Remove-Item -Recurse -Force "$env:APPDATA\PHASE"

# 4. Optional: uninstall Python 3.11.9 and SNAP through Control Panel.
```
