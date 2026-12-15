function resetAtmosphereProducts(workDir)
%RESETATMOSPHEREPRODUCTS Delete the products derived after StaMPS step 5.
%   phase_stamps.resetAtmosphereProducts(WORKDIR) deletes phuw*, scla*,
%   scn* and tca* MAT files in the StaMPS folder WORKDIR and the previous
%   files/atmosphere/current.mat and comparison.mat. It is called before
%   the first (uncorrected) unwrapping of a TRAIN run, so that no cache of
%   an earlier run (with another correction) is reused. The step-5 inputs
%   and the checkpoint are not touched.
%
%   See also phase_stamps.runProcessing, phase_stamps.atmosphereCheckpoint.

for pattern = {'phuw*.mat','scla*.mat','scn*.mat','tca*.mat'}
    files = dir(fullfile(workDir,pattern{1}));
    for k = 1:numel(files)
        delete(fullfile(workDir,files(k).name));
    end
end
folder = fullfile(workDir,'files','atmosphere');
for name = {'current.mat','comparison.mat'}
    path = fullfile(folder,name{1});
    if isfile(path), delete(path); end
end
end
