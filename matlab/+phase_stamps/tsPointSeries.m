function result = tsPointSeries(series, points)
%TSPOINTSERIES Time series that ts_export_batch writes for each point.
%   RESULT = phase_stamps.tsPointSeries(SERIES, POINTS) takes SERIES from
%   phase_stamps.tsPickerSeries and POINTS as a table with variables id,
%   lon, lat and radius_m, and returns a struct array with fields
%     id      - point identifier
%     count   - number of PS within radius_m of the point
%     values  - mean displacement of those PS at each date [mm], as
%               ts_export_batch computes it (empty when count is 0)
%     low     - smallest displacement among those PS at each date [mm]
%     high    - largest displacement among those PS at each date [mm]
%     rate    - mean LOS rate of those PS [mm/yr], from SERIES.rate
%               (NaN when count is 0)
%   The PS are selected with StaMPS' llh2local, as in ts_export_batch, so
%   the page shows exactly the series the export writes. Without StaMPS
%   on the path a local equirectangular projection is used instead.
%   LOW, HIGH and RATE are for display only; the export is unchanged.
%
%   See also phase_stamps.tsPickerSeries.

useStamps = exist('llh2local','file') == 2;
result = struct('id',{},'count',{},'values',{},'low',{},'high',{},'rate',{});
for k = 1:height(points)
    lon0 = points.lon(k);
    lat0 = points.lat(k);
    if useStamps
        xy = llh2local(series.lonlat', [lon0; lat0])' * 1000;
    else
        xy = [(series.lonlat(:,1)-lon0).*111320.*cosd(lat0), ...
              (series.lonlat(:,2)-lat0).*111320];
    end
    in = (xy(:,1).^2 + xy(:,2).^2) <= points.radius_m(k)^2;
    values = []; low = []; high = []; rate = NaN;
    if any(in)
        ph = double(series.ph_mm(in,:));
        values = mean(ph, 1);
        low = min(ph, [], 1);
        high = max(ph, [], 1);
        rate = mean(series.rate(in), 'omitnan');
    end
    result(end+1) = struct('id',char(points.id(k)),'count',nnz(in), ...
        'values',values,'low',low,'high',high,'rate',rate); %#ok<AGROW>
end
end
