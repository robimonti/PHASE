function [times,sources] = acquisitionTimes(cfg,days)
%ACQUISITIONTIMES UTC time of each acquisition, for the ERA5 interpolation.
%   [TIMES, SOURCES] = phase_stamps.acquisitionTimes(CFG, DAYS) returns, for
%   each date in DAYS (datenum), an ISO 8601 UTC string
%   ('yyyy-mm-ddTHH:MM:SSZ') and where it comes from. The time is the
%   first_line_time of a SNAP .dim file of the dataset's stack (see
%   phase_stamps.preprocessingFolder) whose name contains the date; when none is found, the configured CFG.utc_time is
%   used and a line is printed to the log. era5.py interpolates the two
%   ERA5 hours that bracket each time.
%
%   See also phase_stamps.prepareAtmosphere.

stack = phase_stamps.preprocessingFolder(cfg);
files = dir(fullfile(stack,'**','*.dim'));
% The stack that predates tracks holds the folders of the other tracks.
inOtherTrack = startsWith({files.folder},[fullfile(stack,'TRACK_')]);
files = files(~inOtherTrack);
pattern = '<MDATTR name="first_line_time"[^>]*>\s*(\d{2}-[A-Za-z]{3}-\d{4})\s+(\d{2}:\d{2}:\d{2}(?:\.\d+)?)';
times = cell(numel(days),1);
sources = times;
for k = 1:numel(days)
    date = datestr(days(k),'yyyymmdd');
    clock = '';
    source = '';
    for j = 1:numel(files)
        if ~contains(files(j).name,date), continue; end
        text = fileread(fullfile(files(j).folder,files(j).name));
        tokens = regexp(text,pattern,'tokens');
        % A .dim may hold several products: keep the one of this date.
        for q = 1:numel(tokens)
            if strcmp(datestr(datenum(tokens{q}{1},'dd-mmm-yyyy'),'yyyymmdd'),date)
                clock = tokens{q}{2};
                source = ['SNAP ' files(j).name];
                break
            end
        end
        if ~isempty(clock), break; end
    end
    if isempty(clock)
        clock = [cfg.utc_time ':00'];
        source = 'Configured satellite UTC (per-date SNAP metadata unavailable)';
        fprintf('Atmosphere: %s uses configured UTC %s; per-date acquisition time was not found.\n',date,clock);
    end
    times{k} = [datestr(days(k),'yyyy-mm-dd') 'T' clock 'Z'];
    sources{k} = source;
end
end
