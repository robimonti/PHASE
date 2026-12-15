function series=atmosphereSeries(folder,valueType,method)
%ATMOSPHERESERIES Export the same referenced PS/date series used by PHASE.
previous=pwd;cleanup=onCleanup(@()cd(previous));cd(folder); %#ok<NASGU>
before=findall(0,'Type','figure');figures=onCleanup(@()closeNew(before)); %#ok<NASGU>
if strcmp(valueType,'v-dao'),evalc('ps_plot(valueType,method,''ts'',1)');
else,evalc('ps_plot(valueType,''ts'',1)');end
s=load(['ps_plot_ts_' valueType '.mat']);
[days,displacement]=phase_stamps.insertMasterEpoch(s.day,s.master_day,0,s.ph_mm);
series=struct('lonlat',double(s.lonlat),'days',days, ...
    'displacement',double(displacement),'refPs',s.ref_ps,'masterDay',s.master_day);
end
function closeNew(before)
f=setdiff(findall(0,'Type','figure'),before);if ~isempty(f),delete(f);end
end
