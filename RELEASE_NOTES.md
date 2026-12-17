# PHASE v7.6.1

Reliability and usability fixes for the 7.6 workflow. Geometry combination and scientific modelling are unchanged.

- **Robust update restart.** Python discovery, worker preparation and detached children use an isolated interpreter/environment. MATLAB Python settings cannot redirect their standard library. Startup notices and blank lines no longer invalidate the JSON handshake; failures include captured diagnostics.
- **Manual fallback.** If automatic restart cannot be prepared, PHASE offers **Close MATLAB** or **Later**. The verified download stays staged; reopen PHASE from its shortcut to install it. Save unrelated MATLAB work before closing.
- **SNAP resources.** Above 16 GiB RAM, the guard limits tile cache to 70% of the GPT heap and threads to available CPU cores, without adding tile clearing. Smaller machines retain conservative limits. Effective adjustments and their reasons are logged. `PHASE_SNAP_MEMORY_GUARD=off` disables adjustments.
- **Clearer tracks.** The active track name is visible; a selector appears for multiple tracks. **+ Add track** explains the workflow, **Add and switch** selects the new stack, and empty tracks show the next steps.
- **Version consistency.** Application and installer labels are 7.6.1; the manual documents the updated controls.

**Update:** choose **Check for updates → Restart and install**. If the currently installed version cannot prepare automatic restart, the update remains downloaded: save your other MATLAB work, close MATLAB and reopen PHASE from its shortcut. Confirm **v7.6.1**. Existing projects and 7.6.0 model covariance factors remain valid; no rerun is needed solely for this patch.

For a new installation use the versioned installer assets below. Do not clone the repository or use **Code → Download ZIP** as an installer. MATLAB and ESA SNAP remain external prerequisites. Projects must stay outside the installation. Installations older than 7.2.9 need a fresh installation because of the engine layout change.

The macOS Apple Silicon DMG includes the pinned native StaMPS/TRAIN runtime. It is ad-hoc signed, not Apple-notarized; use **System Settings → Privacy & Security → Open Anyway** if Gatekeeper blocks the verified official installer. Linux has automated build/runtime checks, without a new full real-data PSI acceptance claim.
