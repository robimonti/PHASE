function dates = processedDates(folder)
%PROCESSEDDATES Slave dates already added to the Sentinel-1 or COSMO stack.
%   DATES = phase_preprocessing.processedDates(FOLDER) lists the dates
%   (yyyymmdd, sorted cellstr) of the data folder FOLDER with a
%   coregistered product and an interferogram. The interferogram may have
%   been removed after its export to StaMPS: the exported one counts too.
%
%   See also phase_preprocessing.stackStatus.
coreg = pairDates(fullfile(folder,'coreg','*.dim'));
done = [pairDates(fullfile(folder,'ifg','*.dim')) ...
    pairDates(fullfile(folder,'INSAR_*','diff0','*.diff'))];
dates = reshape(intersect(coreg,done),1,[]);
end

function dates = pairDates(pattern)
%PAIRDATES Second date of the <master>_<slave> files matching PATTERN.
files = dir(pattern);
dates = regexp({files.name},'^\d{8}_(\d{8})\.','tokens','once');
dates = unique(cellfun(@(t) t{1},dates(~cellfun(@isempty,dates)),'UniformOutput',false));
end
