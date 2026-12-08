function report = validateCskStack(folder, logFcn)
%VALIDATECSKSTACK Refuse COSMO-SkyMed stacks that are not interferometric.
%   REPORT = phase_preprocessing_beta.validateCskStack(FOLDER, LOGFCN)
%   returns a structure with fields files, unreadable, checked and skipped,
%   and raises an error listing the incompatible files. LOGFCN receives the
%   log messages (default: disp).
%
% Reads the HDF5 metadata of every acquisition below <folder>/master and
% <folder>/slaves and stops before SNAP when the stack mixes acquisition
% geometries that cannot form interferograms:
%   - orbit direction or look side: different line of sight, so the phase
%     of two acquisitions does not describe the same path difference;
%   - polarisation: the interferometric phase of a scatterer depends on
%     the polarisation channel (Cloude & Papathanassiou, 1998, IEEE TGRS);
%   - incidence angle beyond the critical value B_R*tan(theta)/f0, where
%     the range spectra no longer overlap (wavenumber shift; Gatelli et
%     al., 1994, IEEE TGRS). Repeat passes in one beam stay far below it;
%     acquisitions from different beams are degrees apart.
% Mixing CSK and CSG is allowed: both generations use the same carrier and
% orbits designed for cross-generation interferometry.
% Files whose metadata cannot be read are reported and left to SNAP.

if nargin < 2 || isempty(logFcn), logFcn = @(message) disp(message); end
files = [dir(fullfile(folder, 'master', '**', '*.h5')); ...
         dir(fullfile(folder, 'slaves', '**', '*.h5'))];
report = struct('files', {{}}, 'unreadable', {{}}, 'checked', {{}}, 'skipped', {{}});
if isempty(files), return; end

n = numel(files);
meta = repmat(struct('name','','mission','','orbit','','lookSide','', ...
    'polarisation','','beam','','incidence',NaN,'bandwidth',NaN,'frequency',NaN), n, 1);
readable = false(n, 1);
for k = 1:n
    path = fullfile(files(k).folder, files(k).name);
    meta(k).name = files(k).name;
    report.files{end+1} = files(k).name;
    try
        h5info(path, '/');
    catch
        report.unreadable{end+1} = files(k).name;
        continue
    end
    readable(k) = true;
    meta(k).mission = phase_preprocessing_beta.cskAttribute(path, 'Mission ID', {'/'}, 'text');
    meta(k).orbit = phase_preprocessing_beta.cskAttribute(path, 'Orbit Direction', {'/'}, 'text');
    meta(k).lookSide = phase_preprocessing_beta.cskAttribute(path, 'Look Side', {'/'}, 'text');
    meta(k).polarisation = phase_preprocessing_beta.cskAttribute(path, 'Polarisation', {'/S01', '/'}, 'text');
    meta(k).beam = phase_preprocessing_beta.cskAttribute(path, 'Multi-Beam ID', {'/'}, 'text');
    angles = {'/S01/SBI', '/S01', '/'};
    nearAngle = phase_preprocessing_beta.cskAttribute(path, 'Near Incidence Angle', angles, 'number');
    farAngle = phase_preprocessing_beta.cskAttribute(path, 'Far Incidence Angle', angles, 'number');
    meta(k).incidence = mean([nearAngle farAngle], 'omitnan');
    meta(k).bandwidth = phase_preprocessing_beta.cskAttribute(path, 'Range Focusing Bandwidth', {'/S01', '/'}, 'number');
    meta(k).frequency = phase_preprocessing_beta.cskAttribute(path, 'Radar Frequency', {'/'}, 'number');
end

if ~isempty(report.unreadable)
    logFcn(sprintf(['CSK stack check: metadata of %d file(s) could not be read and was not verified: %s'], ...
        numel(report.unreadable), strjoin(report.unreadable, ', ')));
end
meta = meta(readable);
if numel(meta) < 2, return; end

problems = {};
labels = {'orbit','Orbit direction'; 'lookSide','Look side'; 'polarisation','Polarisation'};
for j = 1:size(labels, 1)
    [problem, checked] = categoricalMismatch(meta, labels{j,1}, labels{j,2});
    if checked, report.checked{end+1} = labels{j,2}; else, report.skipped{end+1} = labels{j,2}; end
    if ~isempty(problem), problems{end+1} = problem; end %#ok<AGROW>
end

[problem, method] = incidenceMismatch(meta);
if isempty(method)
    report.skipped{end+1} = 'Incidence angle / beam';
else
    report.checked{end+1} = method;
end
if ~isempty(problem), problems{end+1} = problem; end

if ~isempty(report.skipped)
    logFcn(['CSK stack check: metadata not available, not verified: ' strjoin(report.skipped, ', ') '.']);
end
if ~isempty(problems)
    error('PHASE:CskStackInconsistent', ['The COSMO-SkyMed stack mixes acquisition geometries ', ...
        'that cannot form interferograms. Keep one geometry in the slaves folder and restart ', ...
        'from step 1 with master processing enabled.\n%s'], strjoin(problems, '\n'));
end
logFcn(sprintf('CSK stack check passed for %d acquisitions (%s).', numel(meta), strjoin(report.checked, ', ')));
end

function [problem, checked] = categoricalMismatch(meta, field, label)
%CATEGORICALMISMATCH Message if FIELD takes more than one value in the stack.
problem = '';
values = upper(strtrim({meta.(field)}));
present = ~cellfun(@isempty, values);
checked = any(present);
unique_values = unique(values(present));
if numel(unique_values) < 2, return; end
parts = cell(1, numel(unique_values));
for k = 1:numel(unique_values)
    members = {meta(strcmp(values, unique_values{k})).name};
    parts{k} = sprintf('%s: %d file(s), e.g. %s', unique_values{k}, numel(members), members{1});
end
problem = sprintf('- %s differs: %s.', label, strjoin(parts, '; '));
end

function [problem, method] = incidenceMismatch(meta)
%INCIDENCEMISMATCH Message if incidence angles differ beyond the critical value.
%   Without bandwidth metadata the nominal beam names are compared.
problem = '';
method = '';
theta = [meta.incidence];
bandwidth = [meta.bandwidth];
use = isfinite(theta) & isfinite(bandwidth) & bandwidth > 0;
if nnz(use) >= 2
    method = 'Incidence angle';
    frequency = [meta.frequency];
    frequency(~isfinite(frequency) | frequency <= 0) = 9.6e9;
    % Critical incidence difference for flat terrain (Gatelli et al., 1994).
    critical = rad2deg(min(bandwidth(use)) * tand(median(theta(use))) / max(frequency(use)));
    deviation = abs(theta - median(theta(use)));
    outliers = find(use & deviation > critical);
    if ~isempty(outliers)
        names = arrayfun(@(k) sprintf('%s (%.2f deg)', meta(k).name, theta(k)), outliers, 'UniformOutput', false);
        problem = sprintf(['- Incidence angle: %d file(s) deviate from the stack median %.2f deg by more ', ...
            'than the critical %.2f deg (different beam): %s.'], numel(outliers), ...
            median(theta(use)), critical, strjoin(names, ', '));
    end
    return
end
% Without bandwidth metadata compare nominal beams, only within one mission
% generation because CSK and CSG name their beams differently.
missions = upper(strtrim({meta.mission}));
beams = upper(strtrim({meta.beam}));
present = ~cellfun(@isempty, beams);
if nnz(present) < 2, return; end
method = 'Beam ID';
parts = {};
for mission = reshape(unique(missions(present)), 1, [])
    members = present & strcmp(missions, mission{1});
    unique_beams = unique(beams(members));
    if numel(unique_beams) > 1
        parts{end+1} = sprintf('%s beams %s', mission{1}, strjoin(unique_beams, ', ')); %#ok<AGROW>
    end
end
if ~isempty(parts)
    problem = ['- Beam differs: ' strjoin(parts, '; ') '.'];
end
end
