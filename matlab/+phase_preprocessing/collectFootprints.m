function footprints = collectFootprints(rootDir)
%COLLECTFOOTPRINTS Footprints of the local images, for the map.
%   FOOTPRINTS = phase_preprocessing.collectFootprints(ROOTDIR)
%   returns the Sentinel-1 footprint of one date (from the manifest.safe of
%   its ZIP, or of its two ZIPs with two frames) and one COSMO-SkyMed footprint (from the HDF5 corner attributes)
%   found in the 'slaves' folder: one product is enough to show the stack.
%   Each element has fields id, name, source, selected and coordinates
%   ([lon lat], closed).

template = struct('id', '', 'name', '', 'source', '', ...
    'selected', false, 'coordinates', zeros(0, 2));
footprints = repmat(template, 0, 1);

slavesFolder = fullfile(phase_preprocessing.dataFolder(rootDir), 'slaves');
senFiles = dir(fullfile(slavesFolder, '**', '*.zip'));
shownDate = '';
for k = 1:numel(senFiles)
    if ~isempty(shownDate) && ~contains(senFiles(k).name,shownDate), continue; end
    try
        info = phase_preprocessing.sentinelImageInfo(fullfile(senFiles(k).folder, senFiles(k).name));
        coords = info.footprint;
        if size(coords, 1) < 3, continue; end
        item = template; item.id = ['sen-' num2str(k)];
        item.name = senFiles(k).name; item.source = 'Local Sentinel-1';
        item.selected = true; item.coordinates = coords;
        footprints(end+1) = item; %#ok<AGROW>
        % One date defines the stack footprint.
        shownDate = regexp(item.name,'_\d{8}T','match','once');
        if isempty(shownDate), break; end
    catch
    end
end

cskFiles = dir(fullfile(slavesFolder, '**', '*.h5'));
for k = 1:numel(cskFiles)
    try
        pathValue = fullfile(cskFiles(k).folder, cskFiles(k).name);
        tl = h5readatt(pathValue, '/', 'Estimated Top Left Geodetic Coordinates');
        tr = h5readatt(pathValue, '/', 'Estimated Top Right Geodetic Coordinates');
        br = h5readatt(pathValue, '/', 'Estimated Bottom Right Geodetic Coordinates');
        bl = h5readatt(pathValue, '/', 'Estimated Bottom Left Geodetic Coordinates');
        coords = [tl(2) tl(1); tr(2) tr(1); br(2) br(1); bl(2) bl(1); tl(2) tl(1)];
        item = template; item.id = ['csk-' num2str(k)];
        item.name = cskFiles(k).name; item.source = 'Local COSMO-SkyMed';
        item.selected = true; item.coordinates = double(coords);
        footprints(end+1) = item; %#ok<AGROW>
        break; % Match the stable map: one valid local product defines the stack footprint.
    catch
    end
end
end
