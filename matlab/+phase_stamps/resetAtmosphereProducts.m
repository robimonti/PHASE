function resetAtmosphereProducts(workDir)
%RESETATMOSPHEREPRODUCTS Remove only caches derived after merged wrapped phase.
% Called before the first unwrap of a new TRAIN run; the checkpoint is intact.
for pattern={'phuw*.mat','scla*.mat','scn*.mat','tca*.mat'}
    files=dir(fullfile(workDir,pattern{1}));
    for k=1:numel(files),delete(fullfile(workDir,files(k).name));end
end
folder=fullfile(workDir,'files','atmosphere');
for name={'current.mat','comparison.mat'}
    path=fullfile(folder,name{1});if isfile(path),delete(path);end
end
end
