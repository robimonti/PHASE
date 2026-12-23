function changed = restoreMasterPhase(workDir, plotSource)
%RESTOREMASTERPHASE Undo the double master-phase subtraction of 'v-d' series.
%   CHANGED = phase_stamps.restoreMasterPhase(WORKDIR) corrects
%   ps_plot_ts_v-d.mat after ps_plot('v-d','ts'). StaMPS 4.1 subtracts the
%   master phase C_ps_uw both in the 'v-d' case and in the common 'ts' block
%   (v-do, v-dao and v-dso subtract it once). Each series would then jump by
%   C_ps_uw at the master date. Velocities are not affected. Nothing is
%   changed if the installed ps_plot does not do this, or a second time.
if nargin < 2, plotSource = fileread(which('ps_plot')); end
changed = false;
block = regexp(plotSource,'case\s*\{''v-d''\}(.*?)case\s*\{','tokens','once');
if isempty(block) || ~contains(block{1},'scla.C_ps_uw') || ...
        isempty(regexp(plotSource,'if ts_flag==1[^\n]*master AOE','once'))
    return
end
file = fullfile(char(workDir),'ps_plot_ts_v-d.mat');
series = load(file);
if isfield(series,'masterPhaseRestored'), return; end
scla = load(fullfile(char(workDir),'scla2.mat'));
if ~isfield(scla,'C_ps_uw'), return; end
master = double(scla.C_ps_uw(:));
if numel(master) ~= size(series.ph_mm,1)
    error('PHASE_StaMPS:masterPhaseShape', ...
        'The StaMPS master phase and the v-d series have different PS counts.');
end
master = master - mean(master(series.ref_ps),'omitnan');
ph_mm = series.ph_mm - master*series.lambda*1000/(4*pi);
masterPhaseRestored = true;
save(file,'ph_mm','masterPhaseRestored','-append');
changed = true;
end
