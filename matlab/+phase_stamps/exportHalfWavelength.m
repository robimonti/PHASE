function halfWavelengthMm = exportHalfWavelength(workDir, exportName)
%EXPORTHALFWAVELENGTH Half radar wavelength (mm) of a PSI export.
%   HALFWAVELENGTHMM = phase_stamps.exportHalfWavelength(WORKDIR,
%   EXPORTNAME) is the displacement of one unwrapping cycle. It is read
%   from wavelengthM in EXPORTNAME_series.json (exports from 7.4 on), else
%   from lambda in the StaMPS files of WORKDIR (ps_plot_ts_*.mat, then
%   parms.mat).
%
%   See also phase_stamps.detectUnwrapJumps.
metadata = phase_stamps.seriesMetadata(fullfile(workDir,'EXPORT'),exportName);
lambda = NaN;
if isfield(metadata,'wavelengthM')
    lambda = double(metadata.wavelengthM);
end
sources = [dir(fullfile(workDir,'ps_plot_ts_*.mat')); dir(fullfile(workDir,'parms.mat'))];
for k = 1:numel(sources)
    if isscalar(lambda) && isfinite(lambda) && lambda > 0, break; end
    try
        saved = load(fullfile(sources(k).folder,sources(k).name),'lambda');
        if isfield(saved,'lambda'), lambda = double(saved.lambda); end
    catch
        % An unreadable file is skipped.
    end
end
if ~(isscalar(lambda) && isfinite(lambda) && lambda > 0 && lambda < 1)
    error('PHASE:UnwrapWavelength', ...
        'The radar wavelength of export %s is unknown (no wavelengthM or StaMPS lambda).',exportName);
end
halfWavelengthMm = lambda * 1000 / 2;
end
