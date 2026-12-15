function signature=crossvalidationSignature(inputsFile,engine,options,root)
%CROSSVALIDATIONSIGNATURE Bind reusable folds to data, settings and runtime code.
% maxFolds and output paths are intentionally excluded: extending an identical
% run can reuse completed folds. Each checkpoint also checks its withheld IDs.
settings=struct('schema',1,'engine',engine,'scheme',options.scheme, ...
    'k',options.k,'blockLength',options.blockLength,'seed',options.seed, ...
    'inputSHA256',phase_project.hashFile(inputsFile));
files=[dir(fullfile(root,'matlab','science','*.m')); ...
    dir(fullfile(root,'matlab','+phase_model_science','*.m')); ...
    dir(fullfile(root,'matlab','+phase_model_custom','*.m')); ...
    dir(fullfile(root,'bin','geoSplinter','**','*'))];
files=files(~[files.isdir]);
extra={'paper/crossvalidate_spatiotemporal.m','paper/crossvalidationSignature.m', ...
    'paper/crossvalidationCheckpointMatches.m', ...
    'matlab/+phase_project/hashFile.m','matlab/+phase_model/projectRoot.m'};
paths=arrayfun(@(f)fullfile(f.folder,f.name),files,'UniformOutput',false);
paths=[paths(:);cellfun(@(f)fullfile(root,f),extra(:),'UniformOutput',false)];
paths=sort(paths);settings.code=cell(numel(paths),2);
for k=1:numel(paths)
    settings.code(k,:)={strrep(paths{k}(numel(root)+2:end),'\','/'),phase_project.hashFile(paths{k})};
end
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(unicode2native(jsonencode(settings),'UTF-8'),'int8'));
signature=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[]));
end
