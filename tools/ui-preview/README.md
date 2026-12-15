# PHASE UI preview

Shows the PHASE HTML interface in a browser without MATLAB, to check UI
changes quickly. It does not run any processing.

```bash
python3 tools/ui-preview/serve.py
```

Open <http://127.0.0.1:8765/>. The page reproduces the hub window: section
bar, StaMPS dataset bar and the selected module, at the row heights of
`matlab/+phase_hub/App.m`. Choose section, scenario (idle, unsaved changes,
running, error, completed, no project), first page and window size. The
right-hand panel lists every event the page sends to MATLAB, so a UI change
can be checked for unchanged events.

## How it works

- `serve.py` serves `ui/` the way `phase_project.uiRuntime` stages it
  (module files, then `ui/shared`, images under `assets/`) and adds
  `bridge.js` to every page. Files are read on each request: reload to see
  edits.
- `bridge.js` stands in for the `uihtml` component: it gives the page its
  start-up state through `htmlComponent.Data`, calls `setup()` and records
  `sendEventToMATLAB`. In the browser console,
  `phasePreview.receive("PhaseLog", {time: "10:00:00", message: "…"})`
  sends an event as MATLAB would.
- `fixtures/<module>.json` hold the real schemas and default
  configurations. After changing a schema, regenerate them:

  ```bash
  matlab -batch "addpath('tools/ui-preview'); export_fixtures"
  ```

- `fixtures/stamps_run.txt` is a short synthetic StaMPS log for the
  running scenario (served as the live diary).

Map tiles come from MATLAB and are missing here: maps show the vector
coastline only, and the browser console lists 404s for the tiles.

The preview is a development aid. Every UI change still needs a check in
MATLAB (R2023a or newer) on Windows and macOS.
