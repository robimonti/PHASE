function cskStackSelfTest()
%CSKSTACKSELFTEST Check validateCskStack on synthetic CSK/CSG HDF5 headers.
%   phase_preprocessing_beta.cskStackSelfTest()
root = tempname; mkdir(root);
cleanup = onCleanup(@() rmdir(root, 's')); %#ok<NASGU>
quiet = @(message) [];
base = struct('mission','CSK','orbit','ASCENDING','look','RIGHT','pol','HH', ...
    'beam','H4-05','incidence',[32.0 34.2],'bandwidth',1.1e8);

% Same beam, repeat-pass incidence jitter: accepted, CSK and CSG mixed.
project = newProject(root, 'consistent');
writeHeader(project, 'slaves', 'CSKS1_SCS_B_20250501051200_20250501051207.h5', base);
writeHeader(project, 'slaves', 'CSKS2_SCS_B_20250517051200_20250517051207.h5', ...
    setfield(base, 'incidence', [32.05 34.25])); %#ok<SFLD>
csg = base; csg.mission = 'CSG'; csg.beam = 'S2-05'; csg.incidence = [31.97 34.18];
writeHeader(project, 'master', 'CSG_SSAR2_SCS_B_20250610051200_20250610051207.h5', csg);
report = phase_preprocessing_beta.validateCskStack(project, quiet);
assert(numel(report.files) == 3 && isempty(report.unreadable));
assert(all(ismember({'Orbit direction','Look side','Polarisation','Incidence angle'}, report.checked)));

expectFailure(root, 'orbit', setfield(base, 'orbit', 'DESCENDING'), 'Orbit direction'); %#ok<SFLD>
expectFailure(root, 'look', setfield(base, 'look', 'LEFT'), 'Look side'); %#ok<SFLD>
expectFailure(root, 'pol', setfield(base, 'pol', 'VV'), 'Polarisation'); %#ok<SFLD>
other = base; other.beam = 'H4-09'; other.incidence = [38.5 40.4];
expectFailure(root, 'beam', other, 'Incidence angle');

% Without bandwidth metadata the nominal beam is compared instead.
noBandwidth = base; noBandwidth.bandwidth = [];
otherBeam = other; otherBeam.bandwidth = [];
project = newProject(root, 'beam-id');
writeHeader(project, 'slaves', 'CSKS1_SCS_B_20250501051200_20250501051207.h5', noBandwidth);
writeHeader(project, 'slaves', 'CSKS1_SCS_B_20250517051200_20250517051207.h5', otherBeam);
assertError(@() phase_preprocessing_beta.validateCskStack(project, quiet), 'Beam differs');

% Unreadable files are reported, not rejected (SNAP reports them later).
project = newProject(root, 'fixture');
mkdir(fullfile(project, 'slaves'));
fid = fopen(fullfile(project, 'slaves', 'CSKS1_SCS_B_20250501051200_20250501051207.h5'), 'w');
fwrite(fid, 'HDF fixture'); fclose(fid);
writeHeader(project, 'slaves', 'CSKS1_SCS_B_20250517051200_20250517051207.h5', base);
report = phase_preprocessing_beta.validateCskStack(project, quiet);
assert(numel(report.unreadable) == 1);
disp('PHASE CSK stack geometry self-test passed.');
end

function expectFailure(root, name, odd, expected)
%EXPECTFAILURE Build a stack with one ODD file and expect the EXPECTED error.
project = newProject(root, name);
writeHeader(project, 'slaves', 'CSKS1_SCS_B_20250501051200_20250501051207.h5', ...
    struct('mission','CSK','orbit','ASCENDING','look','RIGHT','pol','HH', ...
    'beam','H4-05','incidence',[32.0 34.2],'bandwidth',1.1e8));
writeHeader(project, 'slaves', 'CSKS3_SCS_B_20250517051200_20250517051207.h5', odd);
assertError(@() phase_preprocessing_beta.validateCskStack(project, @(message) []), expected);
end

function assertError(action, expected)
%ASSERTERROR Assert that ACTION raises an error with identifier EXPECTED.
try
    action();
catch err
    assert(strcmp(err.identifier, 'PHASE:CskStackInconsistent'), err.message);
    assert(contains(err.message, expected), 'Missing "%s" in: %s', expected, err.message);
    return
end
error('PHASE:SelfTest', 'Inconsistent CSK stack was accepted (%s).', expected);
end

function project = newProject(root, name)
%NEWPROJECT Create an empty master/slaves folder tree.
project = fullfile(root, name);
mkdir(project);
end

function writeHeader(project, subfolder, name, spec)
%WRITEHEADER Write a synthetic CSK/CSG HDF5 header described by SPEC.
folder = fullfile(project, subfolder);
if ~isfolder(folder), mkdir(folder); end
path = fullfile(folder, name);
h5create(path, '/S01/SBI', [2 2]);
h5writeatt(path, '/', 'Mission ID', spec.mission);
h5writeatt(path, '/', 'Orbit Direction', spec.orbit);
h5writeatt(path, '/', 'Look Side', spec.look);
h5writeatt(path, '/', 'Multi-Beam ID', spec.beam);
h5writeatt(path, '/S01/SBI', 'Near Incidence Angle', spec.incidence(1));
h5writeatt(path, '/S01/SBI', 'Far Incidence Angle', spec.incidence(2));
h5writeatt(path, '/', 'Radar Frequency', 9.6e9);
h5writeatt(path, '/S01', 'Polarisation', spec.pol);
if ~isempty(spec.bandwidth)
    h5writeatt(path, '/S01', 'Range Focusing Bandwidth', spec.bandwidth);
end
end
