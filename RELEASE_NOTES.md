# PHASE v7.5.2

A clearer update flow with an optional, controlled MATLAB/PHASE restart. Scientific processing is unchanged.

- **Green success state.** An up-to-date installation or a downloaded and verified update is no longer shown with a red error icon.
- **Restart and install / Later.** After download, restart immediately or keep working. Check for updates offers the same choices when a verified update is already staged.
- **Save other MATLAB work first.** The confirmation explains that this MATLAB session, workspace variables and its other figures will close. PHASE collects the live form values from its modules and saves edited configurations before quitting. If saving fails, MATLAB stays open. Processing, downloads and atmospheric operations block restart.
- **Reopen the same project.** A detached worker waits until MATLAB exits, applies the update and starts the installed PHASE launcher. PHASE restores the project and confirms the version. The worker does not force-terminate MATLAB; cancelling exit or failing to close within two minutes leaves the update staged.
- **Recoverable failures.** Engine replacement keeps the usual backup/rollback. Failed staging and restart logs are preserved outside the engine; the previous version is reopened when available. Launch failures retain the resume information for a manual launch.

**Installing this release from 7.5.1 or earlier still needs one manual restart:** download with Check for updates, close MATLAB and reopen PHASE from its shortcut. The new Restart and install button becomes available once 7.5.2 is running, for subsequent updates. Confirm **v7.5.2**.

For a new installation use the versioned installer assets below. Do not clone the repository or use **Code → Download ZIP** as an installer. MATLAB and ESA SNAP remain external prerequisites. Projects must stay outside the installation. Installations older than 7.2.9 need a fresh installation because of the engine layout change.

The macOS Apple Silicon DMG includes the pinned native StaMPS/TRAIN runtime. It is ad-hoc signed, not Apple-notarized; use **System Settings → Privacy & Security → Open Anyway** if Gatekeeper blocks the verified official installer. Linux has automated build/runtime checks, without a new full real-data PSI acceptance claim.
