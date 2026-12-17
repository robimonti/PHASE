function writeSeriesTable(basePath, infoNames, info, timeDays, values, timeOrigin)
%WRITESERIESTABLE Write a time-series table as BASEPATH.xlsx and BASEPATH.csv.
%   phase_stamps.writeSeriesTable(BASEPATH, INFONAMES, INFO, TIMEDAYS,
%   VALUES, TIMEORIGIN) writes the layout of PHASE exports:
%     row 1  - column names: INFONAMES, then the date of each epoch
%              (yyyy-MM-dd, from TIMEORIGIN + TIMEDAYS; 'day_<n>' when
%              TIMEORIGIN is empty)
%     row 2  - 'days' and, under the dates, the epochs in days (TIMEDAYS)
%     rows 3 to end - one row per point: INFO (points x numel(INFONAMES))
%              and VALUES (points x epochs)
%   phase_project.readSeriesExport reads it (the epoch row is the row
%   above the first point). Existing files of the same name are replaced.
%
%   See also phase_stamps.writeSeriesExport, phase_project.readSeriesExport.
timeDays = timeDays(:)';
if isempty(timeOrigin)
    epochNames = compose('day_%g',timeDays);
else
    if ~isdatetime(timeOrigin)
        timeOrigin = datetime(char(string(timeOrigin)),'InputFormat','yyyy-MM-dd');
    end
    epochNames = cellstr(string(dateshift(timeOrigin,'start','day') + days(timeDays), ...
        'yyyy-MM-dd'));
end
header = [cellstr(infoNames(:)') epochNames(:)'];
epochRow = [{'days'} repmat({[]},1,numel(infoNames)-1) num2cell(timeDays)];
data = [info values];

xlsxPath = [basePath '.xlsx'];
csvPath = [basePath '.csv'];
% A shorter table written into an existing workbook would leave stale cells.
if isfile(xlsxPath), builtin('delete',xlsxPath); end
writecell([header; epochRow],xlsxPath,'Range','A1');
if ~isempty(data), writematrix(data,xlsxPath,'Range','A3'); end

handle = fopen(csvPath,'w');
if handle < 0, error('PHASE:SeriesExportWrite','Cannot create %s.',csvPath); end
closer = onCleanup(@() fclose(handle));
fprintf(handle,'%s\n',strjoin(header,','));
fprintf(handle,'days%s%s\n',repmat(',',1,numel(infoNames)-1), ...
    sprintf(',%.15g',timeDays));
clear closer
if ~isempty(data), writematrix(data,csvPath,'WriteMode','append'); end
end
