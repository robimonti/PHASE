# PHASE v7.5.1

Maintenance release for version labels, installer naming and consistent configuration controls. Scientific processing is unchanged; two StaMPS parameters unused by PHASE's single-master workflow have been removed from the interface.

- **Correct Windows version label.** PHASE reads UTF-8 BOM metadata from older installers; new installers write the metadata without a BOM. The source fallback is also v7.5.1, without a `dev` suffix.
- **Versioned installers on every platform:** `PHASE-Installer-v7.5.1-windows-x64.exe`, `PHASE-Installer-v7.5.1-macos-arm64.dmg`, and `PHASE-Installer-v7.5.1-linux-x86_64.AppImage`.
- **Module opening feedback.** A progress dialog stays visible until the chosen module page is ready, and navigation highlights the section immediately.
- **Save on Start everywhere.** Preprocessing and Displacement Modeling now save the visible, validated configuration when starting, as StaMPS PSI already does. Save remains available for storing settings without running.
- **StaMPS parameter guidance.** Each processing parameter has an information button explaining its purpose, options, typical use and PHASE/StaMPS defaults. Hover/focus previews the help; clicking keeps it open.
- **StaMPS yes/no switches.** The interface uses switches while saved configurations and StaMPS still receive `y` or `n`.
- **Locale-independent fields.** Decimal values use a point; dates use YYYY-MM-DD with a calendar picker.
- **Removed unused settings.** `unwrap_alpha` and `unwrap_hold_good_values` are not used in PHASE's StaMPS 4.1 single-master processing. Existing saved configurations remain readable.

Update using **Check for updates**, close MATLAB completely and relaunch PHASE from the application shortcut. Confirm **v7.5.1**. Existing data do not need reprocessing for these interface fixes. Projects must remain outside the installation. Installations older than v7.2.9 need a fresh installation because of the engine layout change.

For a new installation, use the installer assets below. Do not clone the repository or use **Code → Download ZIP** as an installer. MATLAB and ESA SNAP remain external prerequisites.

The macOS Apple Silicon DMG includes the pinned native StaMPS/TRAIN runtime. It is ad-hoc signed, not Apple-notarized; use **System Settings → Privacy & Security → Open Anyway** if Gatekeeper blocks the verified official installer. Linux has automated build/runtime checks, without a new end-to-end real-data PSI acceptance claim.

The PHASE 7.5 manual and editable source remain available from the [v7.5.0 release](https://github.com/robimonti/PHASE/releases/tag/v7.5.0). See these release notes for the updated controls. Atmospheric assessment and ERA5 behavior introduced in 7.5.0 is retained.
