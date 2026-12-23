function info = sentinelImageInfo(pathValue)
%SENTINELIMAGEINFO Orbit, polarisation and footprint of a Sentinel-1 ZIP.
%   INFO = phase_preprocessing.sentinelImageInfo(PATHVALUE) reads the
%   manifest.safe of the image without unpacking it. INFO has fields
%   track (relative orbit), pass ('ASCENDING' or 'DESCENDING'),
%   polarisations (cellstr) and footprint ([lon lat], closed). Values that
%   the manifest does not hold are empty. A damaged ZIP is an error.
info = struct('track',[],'pass','','polarisations',{{}},'footprint',zeros(0,2));
zipObj = java.util.zip.ZipFile(pathValue);
cleanup = onCleanup(@() zipObj.close()); %#ok<NASGU>
entries = zipObj.entries(); manifest = '';
while entries.hasMoreElements()
    entry = entries.nextElement();
    if endsWith(char(entry.getName()), 'manifest.safe')
        stream = zipObj.getInputStream(entry);
        scanner = java.util.Scanner(stream).useDelimiter('\A');
        scannerCleanup = onCleanup(@() scanner.close()); %#ok<NASGU>
        if scanner.hasNext(), manifest = char(scanner.next()); end
        break
    end
end
orbit = regexp(manifest,'relativeOrbitNumber type="start">\s*(\d+)','tokens','once');
if ~isempty(orbit), info.track = str2double(orbit{1}); end
pass = regexp(manifest,'<s1:pass>\s*(\w+)','tokens','once');
if ~isempty(pass), info.pass = upper(pass{1}); end
info.polarisations = unique(cellfun(@(t) t{1},regexp(manifest, ...
    'transmitterReceiverPolarisation>\s*(\w+)','tokens'),'UniformOutput',false));
token = regexp(manifest, '<gml:coordinates>([^<]+)</gml:coordinates>', 'tokens', 'once');
if isempty(token), return; end
pairs = strsplit(strtrim(token{1}));
coords = zeros(numel(pairs), 2);
for k = 1:numel(pairs)
    latLon = strsplit(pairs{k}, ',');
    coords(k,:) = [str2double(latLon{2}), str2double(latLon{1})];
end
if ~isequal(coords(1,:), coords(end,:)), coords(end+1,:) = coords(1,:); end
info.footprint = coords;
end
