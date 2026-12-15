function series = atmosphereSeries(folder,valueType,method)
%ATMOSPHERESERIES Referenced displacement series of a StaMPS folder.
%   SERIES = phase_stamps.atmosphereSeries(FOLDER, VALUETYPE, METHOD) runs
%   ps_plot(VALUETYPE,'ts') in FOLDER, as the PHASE export does, and returns
%     lonlat       - N x 2 PS coordinates;
%     days         - acquisition dates (MATLAB datenum), master included;
%     displacement - N x M LOS displacement [mm], zero at the master;
%     refPs        - reference PS used by ps_plot;
%     masterDay    - master date.
%   VALUETYPE is 'v-do' (no atmospheric correction) or 'v-dao' (corrected
%   with METHOD, e.g. 'a_linear'). Figures opened by ps_plot are closed.
%
%   See also phase_stamps.recordAtmosphere, phase_stamps.compareAtmosphere.

previous = pwd;
cleanup = onCleanup(@()cd(previous)); %#ok<NASGU>
cd(folder);
before = findall(0,'Type','figure');
figures = onCleanup(@()closeNew(before)); %#ok<NASGU>
if strcmp(valueType,'v-dao')
    evalc('ps_plot(valueType,method,''ts'',1)');
else
    evalc('ps_plot(valueType,''ts'',1)');
end
s = load(['ps_plot_ts_' valueType '.mat']);
[days,displacement] = phase_stamps.insertMasterEpoch(s.day,s.master_day,0,s.ph_mm);
series = struct('lonlat',double(s.lonlat),'days',days, ...
    'displacement',double(displacement),'refPs',s.ref_ps,'masterDay',s.master_day);
end

function closeNew(before)
%CLOSENEW Close the figures opened since BEFORE was taken.
f = setdiff(findall(0,'Type','figure'),before);
if ~isempty(f), delete(f); end
end
