function report=compareAtmosphere(workDir,runBaseline)
%COMPAREATMOSPHERE Independent correction-off reprocessing of a frozen checkpoint.
% This branch never changes the run, its exports, configuration or selection.
if nargin<2,runBaseline=false;end
folder=fullfile(workDir,'files','atmosphere');current=fullfile(folder,'current.mat');
if ~isfile(current),error('PHASE:AtmosphereNotAvailable','Complete an unwrapped TRAIN run with this version before assessing the correction.');end
s=load(current);
comparison=fullfile(folder,'comparison.mat');
if runBaseline
    checkpoint=fullfile(folder,'checkpoint');
    if ~isfolder(checkpoint),error('PHASE:AtmosphereNoCheckpoint','No pre-unwrapping checkpoint exists. Enable controlled comparison and restart at Step 5 or earlier.');end
    frozen=load(fullfile(checkpoint,'comparison_config.mat'),'cfg');
    if ~phase_stamps.configsEqual(frozen.cfg,s.cfg)
        error('PHASE:AtmosphereStaleCheckpoint','The checkpoint and correction-on run use different configurations. Restart at Step 5 or earlier.');
    end
    branch=[tempname(folder) '_off'];mkdir(branch);
    previous=pwd;
    cleanup=onCleanup(@()cleanBranch(branch,previous)); %#ok<NASGU>
    copyfile(fullfile(checkpoint,'*.mat'),branch);
    cd(branch); %#ok<NASGU>
    setparm('subtr_tropo','n');
    fprintf('Atmosphere comparison: independent correction-off Steps 6–7.\n');
    stamps(6,7,'n');
    fprintf('Atmosphere comparison: correction-off refinement and export.\n');
    stamps(6,str2double(s.cfg.stamps_last_step),'n');
    baseline=phase_stamps.atmosphereSeries(branch,'v-do',s.cfg.tropo_method);
    if ~isequal(baseline.days,s.corrected.days)||~isequal(baseline.lonlat,s.corrected.lonlat)||~isequal(baseline.refPs,s.corrected.refPs)
        error('PHASE:AtmosphereAlignment','Independent branches do not share PS, dates and reference; comparison was refused.');
    end
    save(comparison,'baseline','-v7.3');cd(previous);
end
if isfile(comparison)
    off=load(comparison,'baseline');before=off.baseline.displacement;kind='independent correction-off branch';
else
    before=s.standard.displacement;kind='export subtraction only (same correction-on processing history)';
end
report=phase_stamps.assessAtmosphere(before,s.corrected.displacement,s.removed, ...
    s.corrected.lonlat,s.corrected.days,s.height,s.cfg);
report.comparisonKind=kind;
report.independentBranch=isfile(comparison);
report.standard=s.standard;report.corrected=s.corrected;report.before=before;
report.cfg=s.cfg;
end
function cleanBranch(path,previous)
cd(previous);
if isfolder(path),rmdir(path,'s');end
end
