function [times,sources]=acquisitionTimes(cfg,days)
%ACQUISITIONTIMES Use per-date SNAP metadata, explicitly record UTC fallback.
% The first-line UTC is used; both bracketing ERA5 hours are interpolated.
files=dir(fullfile(cfg.project_path,'**','*.dim'));
times=cell(numel(days),1);sources=times;
for k=1:numel(days)
    date=datestr(days(k),'yyyymmdd');clock='';source='';
    for j=1:numel(files)
        if ~contains(files(j).name,date),continue;end
        text=fileread(fullfile(files(j).folder,files(j).name));
        tokens=regexp(text,'<MDATTR name="first_line_time"[^>]*>\s*(\d{2}-[A-Za-z]{3}-\d{4})\s+(\d{2}:\d{2}:\d{2}(?:\.\d+)?)','tokens');
        for q=1:numel(tokens)
            if strcmp(datestr(datenum(tokens{q}{1},'dd-mmm-yyyy'),'yyyymmdd'),date)
                clock=tokens{q}{2};source=['SNAP ' files(j).name];break;
            end
        end
        if ~isempty(clock),break;end
    end
    if isempty(clock)
        clock=[cfg.utc_time ':00'];source='Configured satellite UTC (per-date SNAP metadata unavailable)';
        fprintf('Atmosphere: %s uses configured UTC %s; per-date acquisition time was not found.\n',date,clock);
    end
    times{k}=[datestr(days(k),'yyyy-mm-dd') 'T' clock 'Z'];sources{k}=source;
end
end
