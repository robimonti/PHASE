/* Guidance shared by equivalent 1D and 2D controls. The schema provides
   labels, units and defaults so the popovers follow the engine configuration. */
function modelHelpButton(meta) {
  const id = meta.id.replace(/_(DET|STC)[12]D$/, "");
  const guidance = {
    filepathIN: "Choose another displacement export to model a different PSI solution.",
    pythonPath: "Change this path if the report dependencies are installed in a different Python environment.",
    t0IN: "For an undated legacy file, enter the calendar date corresponding to relative day zero.",
    flag_ouputDir: "Enable only when you intend to remove the existing model outputs.",
    markerSize: "Reduce the marker size when nearby PS obscure each other.",
    createAnimatedGif: "Turn this off when you only need the final map or want to shorten rendering time.",
    flag_AOIbb: "Draw a boundary for a new study area, or load a shapefile to reuse a surveyed boundary.",
    filepathAOI: "Choose a polygon shapefile when you already have the study boundary in GIS.",
    lonMinAOI: "Edit the western edge to define a rectangular AOI.",
    lonMaxAOI: "Edit the eastern edge to define a rectangular AOI.",
    latMinAOI: "Edit the southern edge to define a rectangular AOI.",
    latMaxAOI: "Edit the northern edge to define a rectangular AOI.",
    projDim: "Use 1D along a linear feature and 2D for a surface.",
    procType: "Use spatial DET or STC when the results will be combined across viewing geometries.",
    minMonths: "Set a period consistent with the shortest variation the outlier filter should retain.",
    deterministicModelMode: "Choose Custom when you can specify a physical or empirical displacement law.",
    customModelSource: "Use a function file for a model that cannot be expressed as a single formula.",
    customExpression: "Enter the expected displacement law using the parameter names in the table.",
    customParameters: "Estimate unknown coefficients. Fix coefficients obtained independently and enter their uncertainties when known.",
    customFunctionFile: "Select the function that implements your chosen displacement law.",
    customCoordinates: "Use geographic coordinates only for a model defined in longitude and latitude.",
    customOriginX: "Set the origin to match an externally calibrated model (meters, or degrees in geographic mode).",
    customOriginY: "Set the origin to match an externally calibrated model (meters, or degrees in geographic mode).",
    customRestoreTrend: "Disable when the fitted residual trend represents a systematic observation effect.",
    customMemoryGB: "Lower the budget to leave RAM for other work. Reduce the AOI if the dense system exceeds it.",
    cline_resolution: "Use a spacing comparable to the distance between retained PS along the feature.",
    grid_resolution: "Choose a spacing that the PS density supports. Use the same grid for both tracks.",
    step_t_ST: "Increase the spacing when daily output is unnecessary.",
    temporalTrend: "A slow drift across the AOI or at individual PS can bias residual covariance and uncertainty. Compare held-out time blocks before deciding whether to correct it.",
    correlationSpace: "Set a suggested length when independent spatial information supports it.",
    correlationSpaceMax: "Set a limit when the fitted spatial range exceeds the scale supported by the AOI.",
    correlationTime: "Set a suggested duration when you know the signal's persistence.",
    correlationTimeMax: "Set a limit when the fitted temporal range exceeds the support of the acquisition history.",
    correlationTolerance: "Widen the percentage to allow a less tightly constrained covariance fit.",
    varNoise: "Select how the deterministic fit obtains its observation noise variance. Use Manual for an independently estimated variance.",
    varNoise_method: "Use coherence when calibrated coherence products and their equivalent looks are available.",
    varNoise_manual: "Enter an independently estimated displacement noise variance when Manual is selected.",
    coherence_dir: "Select the directory of coherence products from the same SAR stack.",
    constellation: "Select the acquisition sensor when deriving observation variance from coherence.",
    num_looks: "Enter the equivalent number of looks for the supplied coherence product.",
    coll_proc: "Filtering evaluates the observed epochs. Choose prediction to evaluate a regular time grid.",
    coll_step_est: "Choose a time interval in days for the regular prediction grid.",
    min_coll_snr: "Raise the minimum signal-to-noise ratio to require stronger residual signal before collocation.",
    min_coll_corr_samples: "Raise the threshold to require correlation across more sampling intervals.",
    num_spl_method: "Use Automatic to select spline counts from the data. Use Manual for a specified basis size.",
    spline_method: "Choose the criterion for selecting the spline basis size when comparing alternative fits.",
    num_spl_manual: "Specify the number of temporal splines when reproducing a fixed fit.",
    num_spl_row_manual: "Choose the basis count in the row direction for a fixed deterministic spline fit.",
    num_spl_col_manual: "Choose the basis count in the column direction for a fixed deterministic spline fit.",
    num_spl_t_manual: "Specify the time-direction basis count when fitting a fixed space-time spline model.",
    lambda_method: "Let the software select the smoothing weight, or choose Manual to reproduce a known regularization setting.",
    lambda_manual: "Increase the smoothing penalty for a smoother spline fit.",
    min_period_days: "Adjust the shortest permitted periodic component to the sampling interval and expected signal.",
    max_period_days: "Adjust the longest permitted periodic component to the duration of the series.",
    spline_min_knot_intervals: "Increase minimum knot spacing to restrict short-term flexibility.",
    spline_max_fraction: "Lower the fraction to limit the number of fitted splines relative to the observations.",
    detrendMethod: "Estimate residual planes when the residuals contain orbit- or atmosphere-related spatial structure.",
    polyDegreeST: "Set the maximum polynomial degree for the background. Increase only if the spatial and temporal coverage support it.",
    useInclinedMeansST: "Allow an epoch-wise spatial slope when a constant residual offset does not describe the atmospheric field.",
    dtCov_method: "Use Manual to set the width of temporal lag bins used to estimate empirical covariance.",
    dsCov_method: "Width of the distance bins used to estimate empirical spatial covariance. Automatic follows the spacing and the extent of the points; use Manual to set it.",
    dtCov: "Increase the time-bin width when too few observation pairs fall in each temporal lag bin.",
    dsCov: "Increase the distance-bin width when too few PS pairs fall in each spatial lag bin.",
    tCovModel: "Select the temporal kernel using the shape of the empirical covariance over time.",
    sCovModel: "Select the spatial kernel using the shape of the empirical covariance with separation distance.",
    flag_PSinterp: "Enable to export predictions at retained PS locations in addition to the model grid.",
    flag_tsExtr: "Enable to evaluate displacement at station coordinates supplied separately.",
    queryPointSource: "Enter a few points directly, or select a coordinate file for a larger station list.",
    queryPoints: "Use station IDs and WGS84 longitude and latitude when entering points manually.",
    filepath_EXTR: "Select the station coordinate file to evaluate predictions at known locations."
  };
  const lookup = guidance[id] || guidance[id.replace(/_method$/, "")];
  const saved = ModelUI.schema.defaults?.[meta.id];
  const index = asArray(meta.options).indexOf(saved);
  let typical = index >= 0 ? asArray(meta.optionLabels)[index] : saved;
  if (typeof typical === "boolean") typical = typical ? "Enabled" : "Disabled";
  if (meta.id === "pythonPath") typical = "Detected Python installation";
  if (meta.id === "t0IN") typical = "From the export";
  if (meta.id === "customParameters") typical = "One estimated coefficient a";
  if (typical == null || typical === "" || (Array.isArray(typical) && !typical.length)) {
    typical = "Unset until needed";
  }
  const help = {
    what: meta.description || lookup,
    uses: meta.description && lookup ? [lookup] : [],
    defaults: String(typical) + (meta.unit ? " · Unit: " + meta.unit : "")
  };
  if (id === "temporalTrend") {
    help.effects = [
      ["Check only", "Report the residual trends across the AOI and at individual PS."],
      ["Automatic", "Use blocked temporal validation to select a correction and its degree only when supported."],
      ["Linear / quadratic", "Always fit the requested degree. The native fit can include space-time terms and propagates the fitted correction."]
    ];
  }
  return PhaseParamHelp.button(meta.id, meta.label, help);
}
