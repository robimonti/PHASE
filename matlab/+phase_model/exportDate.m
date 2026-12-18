function origin = exportDate(file)
%EXPORTDATE Calendar origin of the relative days in a PHASE export.
%   Read only the header, accounting for a nonzero first relative day.
%   Older undated files return NaT and keep the configured manual origin.
origin = NaT;
if isempty(file) || ~isfile(file), return; end
[folder,base,ext] = fileparts(file);
switch lower(ext)
    case '.csv'
        fid = fopen(file,'r');
        if fid < 0, return; end
        cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
        header = fgetl(fid);
        offsets = fgetl(fid);
        if ischar(header) && ischar(offsets)
            delimiter = ',';
            if contains(header,';'), delimiter = ';'; end
            header = split(erase(string(header),'"'),delimiter);
            offsets = split(erase(string(offsets),'"'),delimiter);
            if numel(header)>=5 && numel(offsets)>=5
                origin = fromEpoch(header(5),str2double(replace(offsets(5),',','.')));
            end
        end
    case '.xlsx'
        try
            cells = readcell(file,'Range','E1:E2');
            if numel(cells)==2
                origin = fromEpoch(cells{1},str2double(string(cells{2})));
            end
        catch ME
            % A file being edited or copied may be temporarily unreadable.
            % Full input validation still runs before the model uses it.
            if ~startsWith(ME.identifier,'MATLAB:'), rethrow(ME); end
        end
end
if isnat(origin)
    meta = phase_stamps.seriesMetadata(folder,base);
    if isfield(meta,'timeOrigin'), origin = fromEpoch(meta.timeOrigin,0); end
end
end

function origin = fromEpoch(epoch,offset)
origin = NaT;
if ~isscalar(offset) || ~isfinite(offset), return; end
if isdatetime(epoch)
    origin = epoch-days(offset);
elseif (ischar(epoch) || isstring(epoch)) && ...
        ~isempty(regexp(char(epoch),'^\d{4}-\d{2}-\d{2}$','once'))
    origin = datetime(epoch,'InputFormat','yyyy-MM-dd')-days(offset);
end
end
