# PHASE design system

Status: **v1 — tokens, shell, buttons, fields, banners, run monitor and map chrome implemented in `ui/shared/phase.css`; hub in `ui/hub/hub.css`.** Not yet implemented: advanced-parameter disclosure, numeric inputs, structured log levels, scientific colour scales, keyboard shortcuts. Preview without MATLAB: `python3 tools/ui-preview/serve.py` (see [`tools/ui-preview/README.md`](../tools/ui-preview/README.md)).

PHASE is a scientific desktop application. The interface should feel calm, precise and dense: the data and the parameters are the content; chrome is quiet. The visual language is restrained Apple-style (system font, generous but consistent spacing, hairline separators, translucent material only where it floats over content). It is not a marketing dashboard.

All tokens and components live in **`ui/shared/phase.css`**, staged into every module by `phase_project.uiRuntime`. Module stylesheets contain only layout specific to that module.

---

## 1. Principles

1. **Data first.** Maps, plots, logs and parameter values get the contrast and the space. Decoration never competes with them.
2. **Density with order.** Do not trade information for whitespace. Use alignment, grouping and type weight to make dense screens readable.
3. **One way to do a thing.** One button system, one field component, one status vocabulary across Preprocessing, StaMPS and Model.
4. **State is always visible.** The user can tell at a glance: what is configured, what is running, what failed, what was produced, and what changed since the last save.
5. **Scientific honesty.** Colour scales do not invent structure; caution texts are content; units are always shown.
6. **Progressive disclosure, never hiding.** Advanced parameters are grouped and collapsible, but always reachable and counted when changed.

---

## 2. Colour

### 2.1 Brand (unchanged identity)

| Token | Value | Use |
|---|---|---|
| `--phase-blue` | `#3565CF` | primary action, active navigation, focus, links, progress |
| `--phase-pink` | `#CB2E6C` | brand accent: module marks, logo only. Not a state colour |
| `--phase-graphite` | `#454646` | primary text |

### 2.2 Neutrals (opaque — no alpha text)

| Token | Value | Contrast on white | Use |
|---|---|---|---|
| `--text` | `#1F2023` | 16.3:1 | body, values, headings |
| `--text-secondary` | `#55575B` | 7.2:1 | labels, descriptions, units |
| `--text-tertiary` | `#66686C` | 5.6:1 (4.8:1 on the sidebar) | help, metadata, timestamps (minimum for any text) |
| `--text-disabled` | `#A6A7AB` | — | disabled controls only |
| `--bg-app` | `#F5F5F7` | | workspace background |
| `--bg-sidebar` | `#EEEEF1` | | module sidebar |
| `--bg-surface` | `#FFFFFF` | | grouped panels, fields, toolbars |
| `--bg-sunken` | `#F0F0F3` | | segmented controls, chips, table headers |
| `--separator` | `rgba(0,0,0,.075)` | | hairlines between rows |
| `--border` | `#E1E1E5` | | quiet outlines |
| `--border-strong` | `#C8C8CD` | | field borders |

`--phase-graphite` stays the brand colour of the logo; UI text uses the darker `--text` for crisper reading.

### 2.3 Semantic

Each state has a **fill** (backgrounds), a **text** colour (AA on white and on its own fill) and an **icon** colour.

| State | Text | Fill | Use |
|---|---|---|---|
| info | `#2C57B5` | `#EEF3FC` | neutral notices, detected values |
| success | `#1F7A3D` | `#EAF5EE` | completed steps, saved |
| warning | `#8A5200` | `#FDF4E4` | unsaved changes, extrapolation, assumptions |
| danger | `#B42F2F` | `#FBECEC` | errors, destructive actions |
| running | `--phase-blue` | `#EEF3FC` | active processing |

Never convey state by colour alone: pair with an icon or a word.

### 2.4 Scientific data colours

Colour is data here; change only the mapping, never values, thresholds or classes.

| Data kind | Scale | Examples in PHASE |
|---|---|---|
| Sequential, positive | perceptually uniform (viridis / cividis family) | amplitude dispersion, coherence, coverage, uncertainty |
| Diverging around zero | balanced, equal-lightness ends (RdBu / vik family), symmetric limits, zero = neutral light grey | LOS velocity, displacement, atmospheric correction, pipeline difference |
| Categorical | Okabe-Ito: `#0072B2 #E69F00 #009E73 #CC79A7 #56B4E9 #D55E00 #F0E442 #000000` | selection stage, unwrapping group status, suitability classes |
| Suitability (ordinal good→poor) | cividis-like ordered steps + text label | preliminary PSI suitability |

Rules: no rainbow / `jet` / HSL hue sweeps; no red–green pairs for opposite meanings; every map has a legend with **unit, limits and sign convention** (e.g. "LOS velocity [mm/yr] · positive = towards satellite"); point outlines (`rgba(0,0,0,.35)`, 0.5 px) keep markers readable over satellite imagery.

---

## 3. Typography

Font stack, identical in every module and the hub:

```css
--font-ui:   system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", "Helvetica Neue", Arial, sans-serif;
--font-mono: ui-monospace, "SF Mono", SFMono-Regular, Menlo, Consolas, "Liberation Mono", monospace;
```

Result: SF Pro on macOS, Segoe UI on Windows, the system font on Linux.

| Token | Size / line height | Weight | Use |
|---|---|---|---|
| `--type-title` | 22 / 28 | 600 | page title (one per page) |
| `--type-heading` | 15 / 20 | 600 | panel / section heading |
| `--type-body` | 13 / 18 | 400 | default text, field values |
| `--type-label` | 12 / 16 | 500 | field labels, buttons, table headers |
| `--type-caption` | 11 / 15 | 400 | help text, units, legends, timestamps |
| `--type-overline` | 11 / 14, `letter-spacing: .06em`, uppercase | 600 | group labels in the sidebar only |
| `--type-mono` | 12 / 18 | 400 | log, paths, numeric tables |

- **Minimum size 11 px.** No 9 or 10 px text.
- Weights: 400, 500, 600 only.
- Numbers that update or align (progress, metrics, tables, coordinates): `font-variant-numeric: tabular-nums`.
- Units are typeset next to the value in `--text-secondary`, with a thin space: `200 m`, `12.4 mm/yr`.
- Sentence case for labels, buttons and headings. Scientific names keep their case (StaMPS, TRAIN, ERA5, SNAP, PS, LOS).

---

## 4. Space, size, layout

Base unit 4 px.

| Token | px | Token | px |
|---|---|---|---|
| `--space-1` | 4 | `--space-5` | 20 |
| `--space-2` | 8 | `--space-6` | 24 |
| `--space-3` | 12 | `--space-8` | 32 |
| `--space-4` | 16 | `--space-10` | 40 |

| Token | Value | Use |
|---|---|---|
| `--radius-sm` | 7 px | fields, selects, nav items |
| `--radius-md` | 10 px | banners, maps, tables, inset areas |
| `--radius-lg` | 12 px | grouped panels, console, cards |
| `--radius-xl` | 16 px | hub workflow cards |
| `--radius-full` | 999 px | buttons (capsules), chips, segmented controls, switches |
| `--control-h` | 30 px (compact 26 px) | buttons, inputs, selects |
| `--shadow-panel` | `0 0 0 .5px rgba(0,0,0,.06), 0 1px 2px rgba(0,0,0,.05)` | resting panels |
| `--shadow-float` | `0 0 0 .5px rgba(0,0,0,.08), 0 8px 28px rgba(0,0,0,.12)` | popovers, toasts, map tooltips |

Layout:
- **Window chrome** 156 px in StaMPS (hub section bar 56 · dataset bar 48 · module toolbar 52), 108 px elsewhere. It was 278 px.
- **Module shell**: sidebar 236 px (212 px below 1150 px) · workspace fluid · inspector 320 px on result pages (reference, unwrapping).
- **Form grid**: 2 columns ≥ 1000 px workspace, 1 column below; label above field; help under field; full-width rows for paths, areas and maps.
- Content max width for forms: 960 px. Maps and logs use the full width.

---

## 5. Materials

- **Opaque by default.** Panels are `--bg-surface` on `--bg-app`, separated by a 1 px `--border`, not by shadows.
- **Glass** (`background: rgba(255,255,255,.72); backdrop-filter: saturate(180%) blur(20px)`) only for elements that float over scrolling or image content: map toolbars, map legends, the module toolbar when content scrolls under it, popovers, toasts.
- No decorative gradients. The only permitted gradient is a scientific colour ramp in a legend.

---

## 6. Components

### Buttons
All buttons are capsules (`--radius-full`), 30 px high, 13 px medium text.

| Variant | Look | Use |
|---|---|---|
| `primary` | blue fill, white text | the one main action of a view (Start processing, Create export). Max one per view |
| `secondary` | blue tint, blue text | ordinary actions (Save, Refresh map, Browse…) |
| `ghost` | no fill, secondary text; grey fill on hover | low-emphasis actions in toolbars (Fit area, Clear view) |
| `danger` | red tint, red text | destructive actions; always confirmed |
| `icon` | 28×28, ghost, with `aria-label` and tooltip | map tools |

States: hover (background shift, no movement), active (darker), focus-visible (ring), disabled (`--text-disabled`, no shadow), busy (inline spinner, label kept, width stable).

### Fields
- Structure: label (+ unit) → control → help / validation message.
- `type="number"` wherever the schema says `number`, with `inputmode="decimal"`, `tabular-nums`, right-aligned value. Invalid input shows a danger border and message; the stored value is **not** coerced by the UI.
- Unit shown as a suffix inside the field when short (`m`, `deg`, `days`), otherwise beside the label.
- Detected values: info tag "Detected" next to the label instead of a tinted field.
- Path fields: monospace value, middle-ellipsis, full path in tooltip, `Browse…` secondary button.
- Selects: native `<select>` styled; options keep their scientific identifiers when those are what the user types elsewhere (e.g. `a_era5`), with a human label when helpful.
- Switches for on/off; segmented control for 2–4 mutually exclusive modes (e.g. full area / sub-area).

### Parameter groups and advanced settings
- Each schema group = one page section with title and one-line subtitle.
- Items with `advanced: true` go in a collapsible **Advanced** block at the end of the group (`<details>`), closed by default.
- The summary line shows the number of advanced values that differ from defaults ("Advanced · 2 changed"); changed fields carry a dot marker.
- Parameter id available on hover/tooltip (e.g. `clap_alpha`) for traceability to StaMPS documentation.
- Empty help texts are filled over time; the UI never invents them.

### Navigation
- Hub: segmented tabs (Project · Preprocessing · StaMPS PSI · Displacement Modeling) with completion dot; current tab `aria-current="page"`.
- Module sidebar: overline group labels (Configuration, Tools); items with SVG icons, not Unicode glyphs; active item blue text on info fill.
- Previous / Next at the bottom of configuration pages.

### Dialogs
- Use MATLAB `uiconfirm` / `uialert` for blocking decisions (as today). HTML dialogs only for in-page tasks (e.g. a confirmation inside a tool page), built on `<dialog>` with focus trap and `Escape` to close.
- Title states the decision; primary button names the action ("Delete coreg folder"), not "OK".

### Status, progress, logs, errors
- **Status vocabulary** (same in all modules): Ready · Unsaved changes · Running · Completed · Failed · Stopped.
- **Run monitor** (`ui/shared/run-monitor.js`, used by all three modules). Each module keeps its own progress logic and passes the monitor what to show:
  - *Status card*: progress ring with the percentage, a state badge, a title that names the current operation ("Step 3 of 7 · Select PS"), one detail line ("Patch 2 of 4"), elapsed / remaining / started, and the run setup on the right.
  - *Callout* under the card when the run ends: the **first** error (with the MATLAB reason line after "Error using …"), or "Completed in 12m 03s" with the number of warnings to review.
  - *Stages*: every stage of the run with done, active (with its detail), failed ("Stopped here"), pending or "Not in this run". Shown only when the module knows its stages (Preprocessing steps 1–6, StaMPS preparation + steps 1–8 + export; Model has none).
  - *Log*: filter All / Warnings / Errors with counts; follows the end only while the reader is at the end ("Jump to latest" otherwise); shows the last 1,500 lines with "Show all".
- **Log levels** come from keywords, checked in this order: decorated headings (`###`, `---`) are headings even when a step name contains "error"; counts such as "0 errors", "errors: 0", "replaced: 0" and mentions of the error log are not errors; then error, warning, heading, success.
- **Errors**:
  - field-level: inline under the field;
  - run-level: the callout above, with "Show errors" to filter the log;
  - transient confirmations: toast (4 s); instructions or failures are **never** toast-only.
- **Empty states**: one sentence saying what is missing and what produces it ("Complete an unwrapped PSI run first."), plus the action if available.

### Shell identity
- The hub's top bar carries the PHASE logo once. Each module's sidebar shows only its own logo, a hairline divider and its number ("Module 1B").
- The hub home uses the run-monitor language: a ring for the workflow (n of 3 steps), the next step as a callout with its action, and one card per step with done / suggested / not started marks.
- The same status card, smaller, shows Sentinel-1 downloads in Preprocessing.
- Every StaMPS tool is an HTML page fed by MATLAB events, TS Points included (`ts-picker.js`, `TsPicker` / `TsPickerData`): no MATLAB panel is drawn over the page.
- The TS Points chart shows what the export writes: each point is the mean of the PS within its radius (`phase_stamps.tsPointSeries`, same selection as `ts_export_batch`). One point is drawn in blue; several are drawn in grey with their mean in pink and the highlighted row in blue. The list shows how many PS each radius holds; 0 means the export skips that point. A shaded band behind the blue series spans the smallest and largest PS of its radius at each date, and the list gives the mean LOS rate of those PS (blue away from the satellite, red towards). Removing a point offers Undo in the status line. Hovering the chart (or the arrow keys when it has focus) shows a rule and a readout with the date and the values; the time axis marks years, or months for short series.
- Under the StaMPS maps (TS Points, Reference area) a LOS-rate histogram replaces the gradient legend: bars in the map colours over −limit…+limit, PS beyond the limit counted at each end, a dashed median, and the median and 5–95 % range in the caption (`rate-histogram.js`).
- After a successful Model run the run page shows the run's figures above the log (`phase_model.resultPreviews` copies them beside the page); a card opens a viewer that steps with the arrow keys and can open the file or the output folder.
- The Hub lists recently opened projects (`phase_hub.recentProjects`, a MATLAB preference) above the workflow; the open project is left out, and moved or deleted projects disappear. The open project and each recent one show their AOI (the last ASF search area) over satellite tiles already cached by the module maps (`phase_hub.aoiPreview`); nothing is downloaded, and without cached tiles the outline sits on a quiet grid. Tiles are drawn as HTML `<img>`, which uihtml loads; SVG `<image>` does not load local files there.

### Fields
- Text, number, date and select controls are **filled**: `--field-fill` on the card, no border, `--radius-field`; hover darkens the fill, focus turns it white with the blue ring. Number fields have no spin buttons (arrow keys still step).
- A path is one control: folder glyph, the path in monospace (placeholder "Not set") and a raised "Browse…" key inside the field.
- Dates keep the system picker with a quiet calendar glyph; the focused part (day, month, year) is tinted.
- With `prefers-contrast: more` fields gain a 1 px edge.

### Choice switch
- Two or three exclusive options inside a field card (`.choice-switch`): a sunken pill with the selected option raised. Used for PSI processing area and AOI source. Not for navigation or filters (those use `.segmented`).

### Maps
- Floating glass toolbar top-left (draw, finish, clear, fit), legend bottom-left, attribution bottom-right, coordinate readout bottom-centre.
- Keyboard: `+`/`-` zoom, arrows pan, `Enter` finish polygon, `Escape` cancel.

### Tables
- Header `--bg-sunken`, `--type-label`; rows 28 px; numeric columns right-aligned with tabular numerals; units in the header (`Before MAD [mm]`).

---

## 7. Motion

| Token | Value | Use |
|---|---|---|
| `--dur-fast` | 120 ms | hover, press, focus |
| `--dur-base` | 180 ms | expand/collapse, toast in |
| `--ease` | `cubic-bezier(.2, 0, 0, 1)` | state changes on screen |
| `--ease-out` | `cubic-bezier(.23, 1, .32, 1)` | things that appear (toast, progress ring) |

Rules, each with its reason:
- **Animate by how often it is seen.** Page switches and anything repeated many times per session do not animate (a fade on every page made navigation feel slow). Toasts and run results, seen occasionally, may.
- **Name the properties**: `transition: background 120ms`, never `all`, so layout never animates by accident.
- **Press feedback** is `transform: scale(.98)` on `:active`, on press, not on release.
- **No `ease-in`** for UI: it delays the first frames, the moment the eye is watching.
- The only loops are status indicators (running dot, active stage, indeterminate ring).
- `prefers-reduced-motion: reduce` removes transitions and loops; `prefers-reduced-transparency: reduce` makes glass surfaces solid; `prefers-contrast: more` makes surfaces solid, separators and borders darker and secondary text stronger.
- No animation libraries: CSS covers every need above.

## 7.1 Worst-case data

Check every screen with the preview's **Worst-case data** scenario (`scenario=stress`): 200-character paths, 4,000-line logs with unbroken file names, 120 patches, a 27-hour run. Text wraps with `overflow-wrap: anywhere` or truncates with an ellipsis and a tooltip; nothing may push the page sideways; controls never disappear at narrow widths.

---

## 8. Accessibility and platform conventions

- WCAG 2.2 AA contrast for all text (≥ 4.5:1; all text tokens in §2 were checked on white, `--bg-app` and their state fills), ≥ 3:1 for icons and focus rings. Hairline borders (`--border`, `--border-strong`) are below 3:1 by design, so a field must also be identifiable by its label and white fill on `--bg-app`; validate this in the pilot.
- Focus ring: `outline: 2px solid var(--phase-blue); outline-offset: 2px` on `:focus-visible`, for every interactive element.
- Full keyboard operation; logical tab order; `aria-live="polite"` for status and log, `role="alert"` for errors, `aria-pressed` / `aria-current` / `aria-expanded` where applicable.
- Shortcuts: `Ctrl/⌘ S` save, `Ctrl/⌘ Enter` start processing (with confirmation if a run will overwrite), `Ctrl/⌘ [ / ]` previous / next section. Show them in button tooltips.
- Respect platform: system font, native selects and date pickers, MATLAB native dialogs for confirmations.
- English UI text only.

---

## 9. Implementation notes

- `ui/shared/phase.css` is loaded first by every `index.html`; existing module variables are mapped to the new tokens during migration (e.g. `--blue: var(--phase-blue)`) so old rules keep working.
- Verify new CSS features against the Chromium embedded in MATLAB R2023a before use.
- Every UI change: preview harness + real MATLAB run on Windows and macOS; no change to MATLAB events or payloads.

### ERA5 access card

Long, blocking first-use work (pip installs, a remote check) is shown as a
`.run-stages` list inside the card, fed by `CdsSetupProgress {stage, state,
detail}` events from MATLAB, with a page-side elapsed timer (MATLAB is busy
while pip runs, the page is not). The outcome is a `.run-callout` (success,
warning or danger) and a status badge in the card header. Secrets are typed in
a password field with a Show/Hide toggle and cleared as soon as they are sent.
