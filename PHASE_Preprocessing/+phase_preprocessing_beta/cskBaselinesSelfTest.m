function cskBaselinesSelfTest()
%CSKBASELINESSELFTEST Check cskBaselines on synthetic orbits of known geometry.
%   phase_preprocessing_beta.cskBaselinesSelfTest()
%
% Three right-looking passes over the AOI centre differ only by a known
% perpendicular offset (plus a parallel offset, which must not count); the
% middle one must be recommended as master.
root = tempname; mkdir(fullfile(root, 'slaves'));
cleanup = onCleanup(@() rmdir(root, 's')); %#ok<NASGU>
bounds = [8.78 8.82 46.06 46.08];
lat = mean(bounds(3:4)); lon = mean(bounds(1:2));
up = [cosd(lat)*cosd(lon), cosd(lat)*sind(lon), sind(lat)];
east = [-sind(lon), cosd(lon), 0];
north = cross(up, east);
a = 6378137; f = 1/298.257223563; e2 = f*(2 - f);
N = a / sqrt(1 - e2*sind(lat)^2);
target = [N*cosd(lat)*cosd(lon), N*cosd(lat)*sind(lon), N*(1 - e2)*sind(lat)];
height = 620e3; incidence = 33;
reference = target + height*up - height*tand(incidence)*east;   % satellite west, looking east
lineOfSight = (target - reference) / norm(target - reference);
across = cross(lineOfSight, north); across = across / norm(across);

offsets = [0 600 1200];
dates = {'20250501', '20250601', '20250701'};
for k = 1:3
    position = reference + offsets(k)*across + 300*(k - 1)*lineOfSight;
    writeOrbit(fullfile(root, 'slaves', sprintf('CSKS%d_SCS_B_HI_05_HH_RA_SF_%s051200_%s051207.h5', k, dates{k}, dates{k})), ...
        position, 7600*north, 10*k, true);
end
writeOrbit(fullfile(root, 'slaves', 'CSKS4_SCS_B_HI_05_HH_RA_SF_20250801051200_20250801051207.h5'), ...
    reference, 7600*north, 0, false);

result = phase_preprocessing_beta.cskBaselines(root, bounds, @(message) []);
assert(result.available, result.message);
assert(numel(result.acquisitions) == 3 && numel(result.excluded) == 1, 'The file without orbit must be excluded.');
baseline = [result.acquisitions.perpendicular];
assert(all(abs(abs(baseline - baseline(1)) - offsets) < 0.5), ...
    'Perpendicular baselines differ from the synthetic offsets: %s', mat2str(baseline, 6));
assert(abs(result.model.incidence - incidence) < 0.5, 'Incidence %.2f deg', result.model.incidence);
expected = 0.031228 * norm(target - reference) * 1.1e8 * tand(result.model.incidence) / 299792458;
assert(abs(result.model.perpendicularCritical - expected) < 1, 'Critical baseline %.1f m', result.model.perpendicularCritical);
assert(result.model.dopplerUsed, 'Doppler metadata was not used.');
assert(strcmp(result.recommended, '20250601'), 'Recommended %s instead of the central pass.', result.recommended);
saved = jsondecode(fileread(fullfile(root, 'csk_master_selection.json')));
assert(strcmp(saved.recommended, '20250601') && numel(saved.ranking) == 3);
disp('PHASE CSK baseline self-test passed.');
end

function writeOrbit(path, position, velocity, doppler, withOrbit)
%WRITEORBIT Write a synthetic CSK HDF5 header, with or without orbit.
h5create(path, '/S01/SBI', [2 2]);
h5writeatt(path, '/', 'Mission ID', 'CSK');
h5writeatt(path, '/', 'Radar Wavelength', 0.031228);
h5writeatt(path, '/S01', 'Range Focusing Bandwidth', 1.1e8);
h5writeatt(path, '/S01', 'Azimuth Focusing Bandwidth', 2.5e3);
h5writeatt(path, '/', 'Centroid vs Range Time Polynomial', [doppler 0 0]);
h5writeatt(path, '/', 'Range Polynomial Reference Time', 0.0043);
h5writeatt(path, '/S01/SBI', 'Zero Doppler Range First Time', 0.0043);
h5writeatt(path, '/S01/SBI', 'Zero Doppler Range Last Time', 0.0045);
if ~withOrbit, return; end
times = (-60:10:60).';
% Stored as written by the CSK processor (row-major N-by-3), which MATLAB
% reads transposed.
h5writeatt(path, '/', 'State Vectors Times', times);
h5writeatt(path, '/', 'ECEF Satellite Position', (position + times*velocity).');
h5writeatt(path, '/', 'ECEF Satellite Velocity', repmat(velocity, numel(times), 1).');
h5writeatt(path, '/', 'Reference UTC', '2025-05-01 00:00:00.000000000');
end
