/* Guidance shown by the "i" button beside each StaMPS PSI parameter.
 *
 * Sources: the StaMPS 4.1 manual (parameter tables and processing notes),
 * StaMPS ps_parms_default.m and the code that reads each parameter. "PHASE"
 * is the PHASE default (phase_stamps.defaultConfig); "StaMPS" the StaMPS
 * default for single-master PS processing. "effects" says what raising or
 * lowering a value (or each option) does; "uses" gives typical situations.
 * They are starting points to test on the data, not rules: check the result
 * plots after each change.
 */
const PSI_PARAM_HELP = {
  amplitude_threshold: {
    what: "Amplitude dispersion threshold used by mt_prep_snap to choose the initial PS candidates: pixels whose brightness is stable over time.",
    defaults: "PHASE 0.40 · StaMPS manual: 0.40–0.42",
    effects: [
      ["Higher", "More candidates, including less stable pixels: more PS in vegetated or rural areas, more noise to weed out and slower Steps 1–4."],
      ["Lower", "Fewer, very stable candidates: faster and cleaner, but sparse coverage outside built-up areas."]
    ],
    uses: [
      "Cities and infrastructure: 0.40–0.42 usually give enough candidates.",
      "Rural or vegetated areas with too few PS after Step 4: try 0.45–0.6.",
      "With few images (roughly fewer than 20) amplitude dispersion is unreliable: expect noisier candidates."
    ]
  },
  master_date: {
    what: "Single master acquisition: every interferogram is formed between this date and another one.",
    defaults: "Detected from the SNAP export",
    uses: [
      "Prefer a date near the centre of the stack in time and perpendicular baseline: shorter baselines mean less decorrelation.",
      "Avoid a master with snow, heavy rain or strong atmosphere: its delay appears in every interferogram."
    ]
  },
  utc_time: {
    what: "UTC acquisition time of the master, used to request GACOS and ERA5 delays at the right hour.",
    defaults: "Read from the SNAP master",
    uses: ["Leave the detected value; change it only if the SNAP metadata are missing or wrong."]
  },
  heading: {
    what: "Satellite heading in degrees, used by TRAIN to orient the tropospheric correction.",
    defaults: "Read from the SNAP parameter file",
    uses: ["Leave the detected value. Sentinel-1 ascending is about 345°, descending about 195°."]
  },
  lambda: {
    what: "Radar wavelength in metres, used to convert phase into displacement.",
    defaults: "Computed from the radar frequency",
    uses: ["Sentinel-1 (C band) ≈ 0.0555 m; COSMO-SkyMed (X band) ≈ 0.0312 m. Leave the computed value."]
  },
  n_cores: {
    what: "Number of parallel MATLAB workers requested for StaMPS.",
    defaults: "PHASE 4",
    effects: [
      ["Higher", "Faster processing, with more memory in use (each worker holds its own data)."],
      ["Lower", "Slower, but safer on computers with little RAM."]
    ],
    uses: ["Use at most the number of physical cores; reduce it if MATLAB runs out of memory on large datasets."]
  },
  stamps_first_step: {
    what: "First StaMPS step to run; earlier results are reused.",
    defaults: "PHASE 1",
    uses: [
      "After changing Step 3 parameters restart from 3; weeding from 4; merge resampling from 5; unwrapping from 6.",
      "After Step 7, rerunning from 6 can reduce unwrapping errors, because SCLA and master atmosphere are removed first.",
      "Use 8 to retry only the SCN filter once Steps 1–7 are complete."
    ]
  },
  stamps_last_step: {
    what: "Last StaMPS step to run.",
    defaults: "PHASE 7",
    effects: [
      ["7", "Stops after the look-angle (DEM) error estimate: the usual end point."],
      ["8", "Adds spatially correlated noise filtering, which smooths atmosphere-like noise but can also remove part of the deformation."]
    ]
  },
  max_topo_err: {
    what: "Largest DEM error (m) a PS may have. It includes the height of the scatterer above the DEM surface, e.g. a roof or a bridge deck.",
    defaults: "PHASE 16 m · StaMPS 20 m",
    effects: [
      ["Higher", "Accepts elevated scatterers (tall buildings, bridges, towers), but noise pixels look more coherent, so selection is less sharp."],
      ["Lower", "Cleaner selection on flat ground with an accurate DEM; elevated structures may be lost."]
    ],
    uses: ["Cities with tall buildings or a coarse DEM: raise it. Flat rural land with a good DEM: the default or lower."]
  },
  filter_grid_size: {
    what: "Grid spacing (m) on which candidates are averaged to estimate the spatially smooth part of the phase (atmosphere, orbit, broad deformation) in Step 2.",
    defaults: "PHASE 40 m · StaMPS 50 m",
    effects: [
      ["Higher", "Smoother, more robust estimate; small, local signals are averaged away."],
      ["Lower", "Follows local signals, more noise and slower; not finer than the image resolution."]
    ],
    uses: ["Sentinel-1: about 20–50 m. COSMO-SkyMed allows finer grids. Window × grid sets the area of the estimate (see CLAP window)."]
  },
  filter_weighting: {
    what: "How candidates are weighted when averaged: by PS probability squared ('P-square') or by signal-to-noise ratio ('SNR').",
    defaults: "PHASE and StaMPS: P-square",
    uses: ["Keep P-square unless you are reproducing a processing that used SNR."]
  },
  gamma_max_iterations: {
    what: "Maximum number of iterations of the γ estimation (a coherence-like quality per pixel) in Step 2.",
    defaults: "PHASE 7 · StaMPS 3",
    effects: [
      ["Higher", "More chances to converge, longer Step 2."],
      ["Lower", "Faster; γ may stop before it is stable."]
    ],
    uses: ["Raise it if the log shows γ still changing when the iterations stop."]
  },
  gamma_change_convergence: {
    what: "Iteration stops when the mean γ changes less than this value.",
    defaults: "PHASE and StaMPS: 0.005",
    effects: [
      ["Higher", "Stops earlier: faster, less refined."],
      ["Lower", "Stricter convergence: slower."]
    ],
    uses: ["The default is adequate in most cases."]
  },
  gamma_stdev_reject: {
    what: "Rejects 'part-time' PS whose quality changes strongly between interferograms. 0 disables it.",
    defaults: "PHASE and StaMPS: 0 (off)",
    effects: [
      ["Above 0", "Removes scatterers that exist only part of the time; smaller values reject more. Slow: it runs a bootstrap for every PS."],
      ["0", "No such rejection."]
    ],
    uses: ["Areas with construction, demolition or seasonal cover during the period."]
  },
  quick_est_gamma_flag: {
    what: "Uses the quicker γ estimation in Step 2.",
    defaults: "PHASE and StaMPS: Yes",
    effects: [["Yes", "Faster, adequate in practice."], ["No", "Slower full estimation."]],
    uses: ["Keep Yes."]
  },
  small_baseline_flag: {
    what: "Small baseline processing instead of single-master persistent scatterers.",
    defaults: "PHASE No",
    uses: ["Keep No: PHASE prepares single-master interferograms from SNAP, and SNAP does not support StaMPS small baseline processing."]
  },
  clap_win: {
    what: "Window (in grid cells) of the CLAP filter that estimates the spatially smooth phase.",
    defaults: "PHASE 16 · StaMPS 32",
    effects: [
      ["Higher", "Uses a wider neighbourhood: more robust where PS are sparse, but mixes in signals that change over short distances."],
      ["Lower", "More local estimate: follows small features, more noise."]
    ],
    uses: ["Window × filter grid ≈ size of the neighbourhood (16 × 40 m ≈ 640 m)."]
  },
  clap_alpha: {
    what: "CLAP α: with β, balances the low-pass and adaptive parts of the filter.",
    defaults: "PHASE and StaMPS: 1",
    uses: ["Keep the default unless you are tuning the filter on known data."]
  },
  clap_beta: {
    what: "CLAP β: strength of the adaptive part of the filter.",
    defaults: "PHASE and StaMPS: 0.3",
    effects: [
      ["Higher", "Stronger adaptive filtering: smoother phase, risk of smoothing real detail."],
      ["Lower", "Weaker filtering: more detail and more noise."]
    ],
    uses: ["Keep the default unless you are tuning the filter on known data."]
  },
  clap_low_pass_wavelength: {
    what: "Cut-off wavelength (m) of the low-pass part of the CLAP filter: longer wavelengths pass.",
    defaults: "PHASE and StaMPS: 800 m",
    effects: [
      ["Higher", "Only broad patterns are kept by the low-pass part."],
      ["Lower", "Shorter patterns pass too: closer to local signals, more noise."]
    ],
    uses: ["Small areas or very local deformation: a shorter wavelength can follow them better."]
  },
  select_method: {
    what: "How Step 3 limits the share of noise pixels among those selected: as a percentage (PERCENT) or as a density per km² (DENSITY).",
    defaults: "PHASE PERCENT · StaMPS DENSITY",
    effects: [
      ["PERCENT", "Adapts to the number of candidates; suited to small or irregular areas."],
      ["DENSITY", "Uniform density of false PS over the area; suited to large scenes."]
    ]
  },
  percent_rand: {
    what: "Maximum accepted percentage of selected pixels that are actually noise (PERCENT method).",
    defaults: "PHASE 1 % · StaMPS 20 %",
    effects: [
      ["Higher", "More PS selected, more of them noisy (Step 4 still removes many)."],
      ["Lower", "Fewer, more reliable PS."]
    ],
    uses: ["Too few PS: raise it. Noisy maps after weeding: lower it."]
  },
  density_rand: {
    what: "Maximum accepted density (per km²) of selected noise pixels (DENSITY method).",
    defaults: "PHASE 25 · StaMPS 20",
    effects: [
      ["Higher", "More PS selected, more of them noisy."],
      ["Lower", "Fewer, more reliable PS."]
    ],
    uses: ["A high value is usually fine here: most noise pixels are dropped in Step 4."]
  },
  weed_time_win: {
    what: "Time window (days) used in weeding to tell signal from noise: motion smoother than this window counts as signal.",
    defaults: "PHASE and StaMPS: 730 days",
    effects: [
      ["Higher", "Assumes smooth, nearly linear motion: seasonal or sudden motion is treated as noise, and those PS may be removed."],
      ["Lower", "Tolerates seasonal or non-linear motion; noisy PS may survive."]
    ],
    uses: ["Seasonal or accelerating motion, or series shorter than two years: reduce it towards the series length."]
  },
  weed_standard_dev: {
    what: "Noise threshold (rad) of Step 4: a PS is dropped if it is noisier than this compared with its neighbours. The StaMPS manual calls it the first parameter to tune.",
    defaults: "PHASE and StaMPS: 1.0",
    effects: [
      ["Higher", "Keeps more PS, including noisier ones: denser maps, noisier series."],
      ["Lower", "Keeps only the most reliable PS: cleaner series, sparser maps."]
    ],
    uses: [
      "Noisy maps: try 0.8 and rerun from Step 4.",
      "Too few PS: try 1.2.",
      "With the maximum noise also at π (3.14) or more, noise weeding is skipped."
    ]
  },
  weed_neighbours: {
    what: "Drops pixels next to a stronger one, which are usually side-lobes of the same scatterer.",
    defaults: "PHASE Yes · StaMPS No (since 2015)",
    effects: [
      ["Yes", "One point per scatterer: no duplicates around bright buildings and bridges."],
      ["No", "Keeps adjacent pixels: more points, some duplicated."]
    ]
  },
  weed_zero_elevation: {
    what: "Drops PS whose DEM height is zero, such as pixels over the sea.",
    defaults: "PHASE and StaMPS: No",
    effects: [["Yes", "Removes sea pixels on coastal scenes."], ["No", "Keeps every height."]],
    uses: ["Coastal scenes where the DEM sets the sea to 0 m."]
  },
  weed_max_noise: {
    what: "Largest noise (rad) a PS may have in any single interferogram; Inf disables it.",
    defaults: "PHASE and StaMPS: Inf",
    effects: [
      ["Finite value", "Also removes PS that are good on average but bad in a few dates (e.g. temporary obstructions, parked vehicles)."],
      ["Inf", "Only the average noise (weeding standard deviation) is used."]
    ]
  },
  merge_resample_size: {
    what: "Grid (m) on which PS are averaged when patches are merged; 0 keeps every PS.",
    defaults: "PHASE and StaMPS: 0",
    effects: [
      ["Higher", "Fewer, averaged points: less noise, less memory, faster unwrapping; individual structures are no longer distinguished."],
      ["0", "Every PS kept at full detail."]
    ],
    uses: [
      "Regional studies, very dense datasets or memory errors: 50–100 m.",
      "Infrastructure and single buildings: keep 0."
    ]
  },
  merge_standard_dev: {
    what: "Noise threshold for the averaged points; used only when merge resample size is above 0.",
    defaults: "PHASE and StaMPS: Inf",
    effects: [["Lower", "Drops noisy averaged points."], ["Inf", "Keeps all averaged points."]]
  },
  unwrap_grid_size: {
    what: "Grid (m) on which the phase is averaged and filtered before unwrapping, i.e. before counting whole phase cycles.",
    defaults: "PHASE 20 m · StaMPS 200 m",
    effects: [
      ["Higher", "Less noise and fewer unwrapping errors, but steep, local deformation can be smoothed or mis-unwrapped."],
      ["Lower", "Preserves local gradients; more sensitive to noise and slower."]
    ],
    uses: [
      "Regional subsidence or noisy data: 100–200 m or more (as the StaMPS manual suggests).",
      "Infrastructure with dense PS and local motion: 20–50 m.",
      "Never above the distance over which deformation changes by about a quarter wavelength in phase (π/2, about 7 mm for Sentinel-1)."
    ]
  },
  unwrap_gold_n_win: {
    what: "Window size of the Goldstein filter applied before unwrapping.",
    defaults: "PHASE 16 · StaMPS 32",
    effects: [
      ["Higher", "Smoother phase over a larger area: more robust, less detail."],
      ["Lower", "Keeps short-wavelength detail, more noise."]
    ]
  },
  unwrap_time_win: {
    what: "Time window (days) used to judge whether a phase jump between neighbouring PS is real or noise.",
    defaults: "PHASE and StaMPS: 730 days",
    effects: [
      ["Higher", "Assumes smooth motion in time: good for steady trends."],
      ["Lower", "Allows seasonal or sudden changes; more sensitive to noise."]
    ],
    uses: ["Seasonal motion, events or short series: reduce it."]
  },
  unwrap_method: {
    what: "StaMPS unwrapping algorithm.",
    defaults: "PHASE and StaMPS: 3D",
    effects: [["3D", "Space–time unwrapping, the accurate choice for single-master PS."], ["3D_QUICK", "Faster, less accurate."]]
  },
  unwrap_gold_alpha: {
    what: "Strength of the Goldstein filter before unwrapping.",
    defaults: "PHASE and StaMPS: 0.8",
    effects: [
      ["Higher", "Stronger smoothing: fewer errors in noisy areas, sharp signals attenuated."],
      ["Lower", "Gentler smoothing: preserves sharp, local deformation."]
    ]
  },
  unwrap_spatial_cost_func_flag: {
    what: "Adds a spatial cost function to the 3D unwrapping.",
    defaults: "PHASE and StaMPS: No",
    effects: [["Yes", "A different weighting of spatial phase jumps; slower."], ["No", "Standard StaMPS unwrapping."]],
    uses: ["Try Yes only if errors persist after the usual changes (grid size, weeding, Step 7 and a rerun of Step 6)."]
  },
  unwrap_prefilter_flag: {
    what: "Filters the phase before unwrapping to reduce noise.",
    defaults: "PHASE and StaMPS: Yes",
    effects: [
      ["Yes", "Less noise; allows SCLA and master atmosphere to be removed when Step 6 is rerun."],
      ["No", "Raw phase: not generally recommended by the StaMPS manual."]
    ]
  },
  unwrap_patch_phase: {
    what: "Uses the Step 3 patch phase as the filtered phase, instead of a Goldstein filter of the PS phase.",
    defaults: "PHASE and StaMPS: No (recommended)",
    uses: ["Keep No."]
  },
  unwrap_la_error_flag: {
    what: "Estimates the look-angle (DEM) error during unwrapping.",
    defaults: "PHASE and StaMPS: Yes",
    effects: [["Yes", "Height errors do not turn into apparent jumps, most useful with long baselines."], ["No", "Faster; risk of errors with long baselines."]]
  },
  subtr_tropo: {
    what: "Removes the estimated troposphere (TRAIN) temporarily during unwrapping and from the Step 7 estimate.",
    defaults: "PHASE Yes · StaMPS No",
    effects: [
      ["Yes", "Easier unwrapping where the atmosphere follows topography or varies strongly."],
      ["No", "No tropospheric model is used."]
    ],
    uses: ["Little gain on small, flat areas, where tropospheric differences are small."]
  },
  tropo_method: {
    what: "Source of the tropospheric correction.",
    defaults: "PHASE GACOS",
    effects: [
      ["GACOS", "Weather-model maps from an external service: needs the GACOS request and download step."],
      ["Linear height–phase", "Estimated from the data where delay follows height: needs relief, and must avoid areas whose deformation correlates with height."],
      ["ERA5", "Computed automatically from CDS (needs a CDS API key); about 30 km resolution, coarse for small areas."]
    ],
    uses: ["With the linear method, draw an estimation polygon on stable ground away from known deformation."]
  },
  select_reest_gamma_flag: {
    what: "Re-estimates the quality γ of each selected PS in Step 3, after removing the PS itself from the filtered phase.",
    defaults: "PHASE and StaMPS: Yes",
    effects: [["Yes", "More accurate selection, slower."], ["No", "Faster, less accurate."]]
  },
  drop_ifg_index: {
    what: "Interferograms (by ps_info number) left out of selection, weeding and unwrapping.",
    defaults: "PHASE and StaMPS: [] (none)",
    uses: ["Drop interferograms ruined by snow, flooding or processing errors; write the numbers separated by spaces."]
  },
  scla_deramp: {
    what: "Estimates and removes a planar ramp per interferogram in Step 7 (orbit errors, long-wavelength atmosphere).",
    defaults: "PHASE Yes · StaMPS No",
    effects: [
      ["Yes", "Removes orbital tilts; on small areas it can also remove deformation broader than the area."],
      ["No", "Keeps broad signals; orbital ramps stay in the data."]
    ],
    uses: ["Wide areas: Yes. Small areas inside a larger subsidence bowl: consider No."]
  },
  scla_method: {
    what: "Norm used to estimate the look-angle error: L2 (least squares) or L1 (robust to outliers).",
    defaults: "PHASE and StaMPS: L2",
    effects: [["L2", "Standard, efficient with clean data."], ["L1", "Less influenced by a few badly unwrapped interferograms."]]
  },
  scla_drop_index: {
    what: "Interferograms excluded from the Step 7 estimate (still used in Step 6).",
    defaults: "PHASE and StaMPS: [] (none)",
    uses: [
      "Add interferograms that look wrongly unwrapped, usually long-baseline ones, then rerun Step 7.",
      "If deformation correlates with baseline it can leak into the estimate: dropping interferograms can break that correlation."
    ]
  },
  scn_wavelength: {
    what: "Spatial scale (m) of the noise removed by Step 8.",
    defaults: "PHASE 50 m · StaMPS 100 m",
    effects: [
      ["Higher", "Removes broader patterns: more atmosphere-like noise, but also broader deformation."],
      ["Lower", "Removes only very local noise; more atmosphere stays."]
    ],
    uses: ["Keep it smaller than the deformation features you need to preserve."]
  },
  scn_time_win: {
    what: "Time window (days) of Step 8: motion smoother in time than this window is kept as deformation.",
    defaults: "PHASE and StaMPS: 365 days",
    effects: [
      ["Higher", "Only very smooth trends are protected: seasonal motion can be filtered out as noise."],
      ["Lower", "Protects faster changes; more noise remains."]
    ]
  },
  scn_kriging_flag: {
    what: "Uses kriging instead of Gaussian weighting for the spatial estimate in Step 8.",
    defaults: "PHASE and StaMPS: No",
    effects: [["Yes", "Adapts to irregular PS density; slower."], ["No", "Gaussian weighting, faster."]]
  },
  ref_centre_lon: {
    what: "Longitude of the reference area: velocities and series are relative to it.",
    defaults: "0 with radius 0: mean of the whole area",
    uses: [
      "A stable area with many PS, near the area of interest and ideally near a GNSS station.",
      "Avoid known deformation, slopes and recent fills."
    ]
  },
  ref_centre_lat: {
    what: "Latitude of the reference area centre.",
    defaults: "0 with radius 0: mean of the whole area",
    uses: ["Check the PS inside the circle with the Reference area tool before exporting."]
  },
  ref_radius: {
    what: "Radius (m) of the reference area; 0 references to the mean of all PS.",
    defaults: "PHASE 0",
    effects: [
      ["Higher", "More PS in the reference: steadier, but more likely to include moving ground."],
      ["Lower", "A precise stable spot; with few PS the reference itself is noisy."]
    ],
    uses: ["Often 100–500 m, holding at least tens of PS."]
  },
  ref_velocity: {
    what: "Velocity (mm/year) assigned to the reference area, e.g. from GNSS projected on the line of sight.",
    defaults: "PHASE 0",
    uses: ["Leave 0 unless an independent measurement of the reference area's motion is available."]
  }
};

/* One popover for all parameters: shown on hover or keyboard focus, kept
   open by a click until the next click outside or Escape. */
const PhaseParamHelp = (() => {
  let popover = null;
  let owner = null;
  let pinned = false;

  function ensurePopover() {
    if (popover) return popover;
    popover = document.createElement("div");
    popover.className = "param-help-popover";
    popover.setAttribute("role", "tooltip");
    popover.id = "param-help-popover";
    popover.hidden = true;
    document.body.appendChild(popover);
    document.addEventListener("click", event => {
      if (!pinned || event.target.closest(".param-info") || event.target.closest(".param-help-popover")) return;
      hide(true);
    });
    document.addEventListener("keydown", event => { if (event.key === "Escape") hide(true); });
    window.addEventListener("resize", () => hide(true));
    document.addEventListener("scroll", () => { if (owner) place(owner); }, true);
    return popover;
  }

  function fill(id, label) {
    const help = PSI_PARAM_HELP[id];
    const box = ensurePopover();
    box.replaceChildren();
    const head = document.createElement("div");
    head.className = "param-help-head";
    const title = document.createElement("strong"); title.textContent = label;
    const code = document.createElement("code"); code.textContent = id;
    head.append(title, code);
    const what = document.createElement("p"); what.textContent = help.what;
    box.append(head, what);
    if (help.effects?.length) {
      const effects = document.createElement("dl");
      effects.className = "param-help-effects";
      help.effects.forEach(([choice, effect]) => {
        const term = document.createElement("dt"); term.textContent = choice;
        const detail = document.createElement("dd"); detail.textContent = effect;
        effects.append(term, detail);
      });
      box.appendChild(effects);
    }
    if (help.uses?.length) {
      const heading = document.createElement("div");
      heading.className = "param-help-label";
      heading.textContent = "Typical use";
      const list = document.createElement("ul");
      help.uses.forEach(use => { const item = document.createElement("li"); item.textContent = use; list.appendChild(item); });
      box.append(heading, list);
    }
    if (help.defaults) {
      const defaults = document.createElement("p");
      defaults.className = "param-help-defaults";
      defaults.textContent = `Default: ${help.defaults}`;
      box.appendChild(defaults);
    }
  }

  function place(button) {
    const box = ensurePopover();
    const anchor = button.getBoundingClientRect();
    const width = Math.min(360, window.innerWidth - 24);
    box.style.width = `${width}px`;
    let left = Math.min(Math.max(12, anchor.left - 16), window.innerWidth - width - 12);
    let top = anchor.bottom + 8;
    const height = box.offsetHeight;
    if (top + height > window.innerHeight - 12) top = Math.max(12, anchor.top - height - 8);
    box.style.left = `${left}px`;
    box.style.top = `${top}px`;
  }

  function show(button, keep) {
    fill(button.dataset.helpId, button.dataset.helpLabel);
    const box = ensurePopover();
    box.hidden = false;
    owner?.setAttribute("aria-expanded", "false");
    owner = button;
    pinned = Boolean(keep);
    button.setAttribute("aria-expanded", "true");
    place(button);
  }

  function hide(force) {
    if (!popover || (pinned && !force)) return;
    popover.hidden = true;
    owner?.setAttribute("aria-expanded", "false");
    owner = null;
    pinned = false;
  }

  /** "i" button for parameter ID, or null when there is no guidance. */
  function button(id, label) {
    if (!PSI_PARAM_HELP[id]) return null;
    const element = document.createElement("button");
    element.type = "button";
    element.className = "param-info";
    element.textContent = "i";
    element.dataset.helpId = id;
    element.dataset.helpLabel = label;
    element.setAttribute("aria-label", `About ${label}`);
    element.setAttribute("aria-describedby", "param-help-popover");
    element.setAttribute("aria-expanded", "false");
    element.addEventListener("mouseenter", () => { if (!pinned) show(element, false); });
    element.addEventListener("mouseleave", () => hide(false));
    element.addEventListener("focus", () => { if (!pinned) show(element, false); });
    element.addEventListener("blur", () => hide(false));
    element.addEventListener("click", event => {
      event.preventDefault();
      if (pinned && owner === element) hide(true);
      else show(element, true);
    });
    return element;
  }

  return { button, hide };
})();
