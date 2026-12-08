function result = cskBaselines(folder, bounds, logFcn)
%CSKBASELINES Baselines of a COSMO-SkyMed stack and master ranking.
% RESULT = CSKBASELINES(FOLDER, BOUNDS) reads every HDF5 acquisition below
% FOLDER/master and FOLDER/slaves, computes for the AOI centre (BOUNDS =
% [lon_min lon_max lat_min lat_max], ellipsoid height 0 m) the
% perpendicular baseline from the orbit state vectors and the Doppler
% centroid, and ranks every acquisition as master by the mean expected
% interferometric coherence with the rest of the stack (Hooper et al.,
% 2007, JGR 112, B07407; decorrelation model of Zebker & Villasenor, 1992,
% IEEE TGRS 30(5)):
%
%   rho = (1 - f(dT/Tc)) * (1 - f(dBperp/Bc)) * (1 - f(dFdc/Fc)),
%   f(x) = min(|x|, 1),
%
% with Tc = 5 years (Hooper et al., 2007), Bc the critical perpendicular
% baseline lambda*R*B_R*tan(theta)/c (Gatelli et al., 1994, IEEE TGRS
% 32(4)) and Fc the processed azimuth bandwidth. The result is also saved
% to FOLDER/csk_master_selection.json for the master selector and the UI.

if nargin < 3 || isempty(logFcn), logFcn = @(message) disp(message); end
c = 299792458;
temporalCriticalDays = 5 * 365.25;

files = [dir(fullfile(folder, 'master', '**', '*.h5')); ...
         dir(fullfile(folder, 'slaves', '**', '*.h5'))];
result = struct('schema', 1, 'available', false, 'message', '', ...
    'generated', char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
    'bounds', double(bounds(:).'), 'target', [mean(bounds(1:2)) mean(bounds(3:4))], ...
    'model', struct(), 'acquisitions', struct([]), 'excluded', struct([]), ...
    'ranking', {{}}, 'recommended', '');

% One acquisition per date: CSK delivers one HDF5 per scene.
dates = {};
entries = struct('date', {}, 'time', {}, 'file', {}, 'path', {});
for k = 1:numel(files)
    token = regexp(files(k).name, '_(\d{8})(\d{6})_', 'tokens', 'once');
    if isempty(token), continue; end
    if any(strcmp(dates, token{1}))
        logFcn(sprintf('Baselines: %s ignored, date %s already read from another file.', files(k).name, token{1}));
        continue
    end
    dates{end+1} = token{1}; %#ok<AGROW>
    hhmmss = token{2};
    entries(end+1) = struct('date', token{1}, 'time', [hhmmss(1:2) ':' hhmmss(3:4) ':' hhmmss(5:6)], ... %#ok<AGROW>
        'file', files(k).name, 'path', fullfile(files(k).folder, files(k).name));
end
[~, order] = sort({entries.date});
entries = entries(order);

target = geodeticToEcef(result.target(2), result.target(1), 0);
excluded = struct('file', {}, 'reason', {});
acquisitions = struct('date', {}, 'time', {}, 'file', {}, 'mission', {}, ...
    'position', {}, 'velocity', {}, 'doppler', {}, 'wavelength', {}, ...
    'rangeBandwidth', {}, 'azimuthBandwidth', {});
for k = 1:numel(entries)
    try
        acquisitions(end+1) = readAcquisition(entries(k), target); %#ok<AGROW>
    catch err
        excluded(end+1) = struct('file', entries(k).file, 'reason', err.message); %#ok<AGROW>
        logFcn(sprintf('Baselines: %s excluded (%s).', entries(k).file, err.message));
    end
end
result.excluded = excluded;
if numel(acquisitions) < 2
    result.message = 'At least two acquisitions with readable orbit metadata are required.';
    writeResult(folder, result);
    return
end

% Geometry at the first acquisition; baselines are expressed in its frame,
% so the baseline of any pair is the difference of the two values.
reference = acquisitions(1);
lineOfSight = target - reference.position;
slantRange = norm(lineOfSight);
lineOfSight = lineOfSight / slantRange;
across = cross(lineOfSight, reference.velocity);
across = across / norm(across);
normal = ellipsoidNormal(result.target(2), result.target(1));
incidence = acosd(dot(normal, -lineOfSight));

wavelength = median([acquisitions.wavelength], 'omitnan');
rangeBandwidth = min([acquisitions.rangeBandwidth]);
azimuthBandwidth = min([acquisitions.azimuthBandwidth]);
if ~isfinite(rangeBandwidth)
    result.message = 'Range bandwidth metadata is missing; the critical baseline cannot be computed.';
    writeResult(folder, result);
    return
end
perpendicularCritical = wavelength * slantRange * rangeBandwidth * tand(incidence) / c;

n = numel(acquisitions);
days = datenum({acquisitions.date}, 'yyyymmdd'); %#ok<DATNM>
perpendicular = zeros(n, 1);
for k = 1:n
    perpendicular(k) = dot(acquisitions(k).position - reference.position, across);
end
doppler = [acquisitions.doppler].';
useDoppler = all(isfinite(doppler)) && isfinite(azimuthBandwidth) && azimuthBandwidth > 0;

score = zeros(n, 1);
for m = 1:n
    others = setdiff(1:n, m);
    rho = (1 - min(abs(days(others) - days(m)) / temporalCriticalDays, 1)) .* ...
          (1 - min(abs(perpendicular(others) - perpendicular(m)) / perpendicularCritical, 1));
    if useDoppler
        rho = rho .* (1 - min(abs(doppler(others) - doppler(m)) / azimuthBandwidth, 1));
    end
    score(m) = mean(rho);
end
[~, ranking] = sort(score, 'descend');

result.available = true;
result.model = struct('reference', 'Hooper et al. (2007); Zebker & Villasenor (1992); Gatelli et al. (1994)', ...
    'temporalCriticalDays', temporalCriticalDays, 'perpendicularCritical', perpendicularCritical, ...
    'dopplerCritical', azimuthBandwidth, 'dopplerUsed', useDoppler, 'wavelength', wavelength, ...
    'rangeBandwidth', rangeBandwidth, 'slantRange', slantRange, 'incidence', incidence, ...
    'targetHeight', 0);
result.acquisitions = struct('date', {acquisitions.date}, 'time', {acquisitions.time}, ...
    'file', {acquisitions.file}, 'mission', {acquisitions.mission}, ...
    'perpendicular', num2cell(perpendicular.'), 'doppler', num2cell(doppler.'), ...
    'score', num2cell(score.'));
result.ranking = {acquisitions(ranking).date};
result.recommended = acquisitions(ranking(1)).date;
result.message = sprintf(['%d acquisitions; critical perpendicular baseline %.0f m; ', ...
    'baseline span %.0f m; recommended master %s (mean expected coherence %.2f).'], ...
    n, perpendicularCritical, max(perpendicular) - min(perpendicular), ...
    result.recommended, score(ranking(1)));
if ~useDoppler
    result.message = [result.message ' Doppler centroid metadata incomplete: Doppler term not used.'];
end
logFcn(['Baselines: ' result.message]);
writeResult(folder, result);
end

function acquisition = readAcquisition(entry, target)
%READACQUISITION Orbit, Doppler and geometry of one acquisition seen from TARGET.
path = entry.path;
read = @(name, locations, kind) phase_preprocessing_beta.cskAttribute(path, name, locations, kind);
times = read('State Vectors Times', {'/'}, 'vector');
positions = read('ECEF Satellite Position', {'/'}, 'xyz');
velocities = read('ECEF Satellite Velocity', {'/'}, 'xyz');
if numel(times) < 2 || size(positions, 1) ~= numel(times) || size(velocities, 1) ~= numel(times)
    error('PHASE:CskOrbitMissing', 'orbit state vectors are missing or inconsistent');
end
[times, order] = sort(times);
orbit = struct('t', times, 'p', positions(order, :), 'v', velocities(order, :));
[position, velocity] = zeroDoppler(orbit, target);

wavelength = read('Radar Wavelength', {'/'}, 'number');
if ~isfinite(wavelength)
    frequency = read('Radar Frequency', {'/'}, 'number');
    wavelength = 299792458 / frequency;
end
if ~isfinite(wavelength) || wavelength <= 0
    error('PHASE:CskWavelengthMissing', 'radar wavelength is missing');
end
rangeBandwidth = read('Range Focusing Bandwidth', {'/S01', '/'}, 'number');
if ~isfinite(rangeBandwidth)
    % The transmitted chirp bandwidth is the chirp rate times its length.
    rangeBandwidth = abs(read('Range Chirp Rate', {'/S01', '/'}, 'number')) * ...
        read('Range Chirp Length', {'/S01', '/'}, 'number');
end
azimuthBandwidth = read('Azimuth Focusing Bandwidth', {'/S01', '/'}, 'number');

% Doppler centroid at mid range from the range-time polynomial (Hz, s).
doppler = NaN;
coefficients = read('Centroid vs Range Time Polynomial', {'/', '/S01'}, 'vector');
referenceTime = read('Range Polynomial Reference Time', {'/', '/S01'}, 'number');
firstTime = read('Zero Doppler Range First Time', {'/S01/SBI', '/S01', '/'}, 'number');
lastTime = read('Zero Doppler Range Last Time', {'/S01/SBI', '/S01', '/'}, 'number');
if ~isempty(coefficients) && all(isfinite([referenceTime firstTime lastTime]))
    tau = (firstTime + lastTime) / 2 - referenceTime;
    doppler = sum(coefficients(:).' .* tau .^ (0:numel(coefficients) - 1));
end

mission = read('Mission ID', {'/'}, 'text');
if isempty(mission), mission = read('Satellite ID', {'/'}, 'text'); end
acquisition = struct('date', entry.date, 'time', entry.time, 'file', entry.file, ...
    'mission', mission, 'position', position, 'velocity', velocity, ...
    'doppler', doppler, 'wavelength', wavelength, 'rangeBandwidth', rangeBandwidth, ...
    'azimuthBandwidth', azimuthBandwidth);
end

function [position, velocity] = zeroDoppler(orbit, target)
%ZERODOPPLER Satellite state when TARGET is at zero Doppler.
% Newton iteration on (S(t) - P) . V(t) = 0 along the Hermite orbit.
t = mean(orbit.t([1 end]));
for iteration = 1:50
    [position, velocity] = orbitAt(orbit, t);
    step = dot(position - target, velocity) / dot(velocity, velocity);
    t = t - step;
    if abs(step) < 1e-7, break; end
end
if t < orbit.t(1) || t > orbit.t(end)
    error('PHASE:CskTargetOutsideOrbit', 'the AOI centre is not imaged within the orbit time span');
end
[position, velocity] = orbitAt(orbit, t);
end

function [position, velocity] = orbitAt(orbit, t)
%ORBITAT Satellite position and velocity at time T.
% Cubic Hermite interpolation of position and velocity state vectors.
index = find(orbit.t <= t, 1, 'last');
if isempty(index), index = 1; end
index = min(index, numel(orbit.t) - 1);
t0 = orbit.t(index); h = orbit.t(index + 1) - t0; x = (t - t0) / h;
p0 = orbit.p(index, :); p1 = orbit.p(index + 1, :);
v0 = orbit.v(index, :); v1 = orbit.v(index + 1, :);
position = (2*x^3 - 3*x^2 + 1) * p0 + (x^3 - 2*x^2 + x) * h * v0 + ...
           (-2*x^3 + 3*x^2) * p1 + (x^3 - x^2) * h * v1;
velocity = (6*x^2 - 6*x) / h * p0 + (3*x^2 - 4*x + 1) * v0 + ...
           (-6*x^2 + 6*x) / h * p1 + (3*x^2 - 2*x) * v1;
end

function xyz = geodeticToEcef(lat, lon, height)
%GEODETICTOECEF WGS84 geodetic coordinates to Earth-centred Cartesian (m).
a = 6378137; f = 1/298.257223563; e2 = f * (2 - f);
N = a / sqrt(1 - e2 * sind(lat)^2);
xyz = [(N + height) * cosd(lat) * cosd(lon), (N + height) * cosd(lat) * sind(lon), ...
       (N * (1 - e2) + height) * sind(lat)];
end

function n = ellipsoidNormal(lat, lon)
%ELLIPSOIDNORMAL Unit normal of the WGS84 ellipsoid (local up).
n = [cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat)];
end

function writeResult(folder, result)
%WRITERESULT Save RESULT as FOLDER/csk_master_selection.json.
fid = fopen(fullfile(folder, 'csk_master_selection.json'), 'w');
if fid < 0, return; end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s', jsonencode(result, 'PrettyPrint', true));
end
