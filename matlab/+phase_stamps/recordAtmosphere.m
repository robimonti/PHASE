function recordAtmosphere(workDir,cfg)
%RECORDATMOSPHERE Freeze correction-on series and exact export subtraction.
folder=fullfile(workDir,'files','atmosphere');if ~isfolder(folder),mkdir(folder);end
standard=phase_stamps.atmosphereSeries(workDir,'v-do',cfg.tropo_method);
corrected=phase_stamps.atmosphereSeries(workDir,'v-dao',cfg.tropo_method);
if ~isequal(standard.days,corrected.days)||~isequal(standard.lonlat,corrected.lonlat)||~isequal(standard.refPs,corrected.refPs)
    error('PHASE:AtmosphereAlignment','Atmospheric exports have different PS, dates or reference.');
end
removed=standard.displacement-corrected.displacement;
v=load(fullfile(workDir,'psver.mat'));h=load(fullfile(workDir,sprintf('hgt%d.mat',v.psver)));
height=double(h.hgt(:));
save(fullfile(folder,'current.mat'),'standard','corrected','removed','cfg','height','-v7.3');
end
