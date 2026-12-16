function info = exportWrappedPhase(workDir, exportName, centre, radiusMeters, timeOrigin)
%EXPORTWRAPPEDPHASE Export the wrapped phase of a StaMPS PS dataset.
%   INFO = phase_stamps.exportWrappedPhase(WORKDIR, EXPORTNAME, CENTRE,
%   RADIUSMETERS, TIMEORIGIN) writes WORKDIR/EXPORT/EXPORTNAME_phW.csv and
%   .xlsx (layout of phase_stamps.writeSeriesTable: point, lon, lat, then
%   one column per acquisition) and EXPORTNAME_phW.json, and returns that
%   metadata.
%
%   The phase is the StaMPS wrapped phase after Step 5 (rc<N>.mat: the
%   spatially uncorrelated look-angle error and the master contribution are
%   removed), in radians in [-pi, pi]:
%     - the master acquisition is 0 (StaMPS subtracts the master
%       contribution from every column, the master's own included);
%     - every acquisition is referenced to the reference area of the
%       displacement export (ref_centre_lonlat and ref_radius of parms.mat,
%       through StaMPS ps_setref): the phase of the complex mean of the
%       reference PS is subtracted, so a common phase of the whole scene
%       (atmosphere, orbit) does not remain;
%     - the PS within RADIUSMETERS of CENTRE = [lon lat] are written (all PS
%       when RADIUSMETERS is 0), with their number in the whole dataset, the
%       same as in the displacement export.
%   As in StaMPS, displacement [mm] = -phase * lambda/(4*pi) * 1000, so a
%   positive phase change means motion away from the satellite. The phase
%   is wrapped: it cannot be turned into displacement without unwrapping.
%   TIMEORIGIN is the date of day 0 of the time axis.
%
%   Run in a StaMPS dataset after Step 5, with StaMPS on the path.
%
%   See also phase_stamps.wrappedPhaseSubset, phase_stamps.writeSeriesTable.

previous = pwd;
restore = onCleanup(@() cd(previous));
cd(workDir);
v = load('psver.mat','psver');
ps = load(sprintf('ps%d.mat',v.psver),'lonlat','day','master_day');
rcFile = sprintf('rc%d.mat',v.psver);
if ~isfile(rcFile)
    error('PHASE_StaMPS:wrappedMissing', ...
        'The wrapped phase (%s) is created by StaMPS Step 5: run Step 5 first.',rcFile);
end
rc = load(rcFile,'ph_rc');
phase = double(rc.ph_rc);
if size(phase,1) ~= size(ps.lonlat,1) || size(phase,2) ~= numel(ps.day)
    error('PHASE_StaMPS:wrappedDates', ...
        'Wrapped phase columns do not match StaMPS acquisition dates.');
end

% Unit phasors; PS with a zero amplitude in an acquisition stay NaN there.
magnitude = abs(phase);
phase = phase./magnitude;
phase(magnitude == 0) = NaN;

masterIndex = find(ps.day == ps.master_day,1);
if isempty(masterIndex)
    masterIndex = sum(ps.master_day > ps.day) + 1;
end
phase(:,masterIndex) = 1;

referencePs = ps_setref;
referenced = ~(isscalar(referencePs) && referencePs == 0);
if referenced
    common = sum(phase(referencePs,:),1,'omitnan');
    common = common./abs(common);
    common(~isfinite(common)) = 1;
    phase = phase.*conj(common);
end

[indices,radians] = phase_stamps.wrappedPhaseSubset(ps.lonlat,phase,centre,radiusMeters);
timeDays = double(ps.day(:)') - datenum(timeOrigin); %#ok<DATNM> % StaMPS dates are datenum
phase_stamps.writeSeriesTable(fullfile(workDir,'EXPORT',[exportName '_phW']), ...
    {'point','lon','lat'},[indices double(ps.lonlat(indices,:))], ...
    timeDays,radians,timeOrigin);

parms = load('parms.mat','lambda');
info = struct( ...
    'quantity','wrapped interferometric phase', ...
    'unit','radian', ...
    'source',rcFile, ...
    'corrections','StaMPS Step 5: spatially uncorrelated look-angle error and master contribution removed', ...
    'masterDate',char(datetime(ps.master_day,'ConvertFrom','datenum'),'yyyy-MM-dd'), ...
    'masterPhase','zero', ...
    'reference',ternary(referenced, ...
        'complex mean of the reference PS of the displacement export (ref_centre_lonlat, ref_radius)', ...
        'none (ref_radius is -Inf)'), ...
    'referencePsCount',ternary(referenced,numel(referencePs),0), ...
    'selectionCenterLonLat',double(centre(:)'), ...
    'selectionRadiusMeters',radiusMeters, ...
    'exportedPsCount',numel(indices), ...
    'pointNumbers','as in the displacement export of the dataset', ...
    'signConvention','displacement_mm = -phase * lambda/(4*pi) * 1000 (positive towards the satellite)', ...
    'wavelengthM',parms.lambda, ...
    'timeOrigin',char(datetime(timeOrigin),'yyyy-MM-dd'), ...
    'timeAxis','days since timeOrigin');
phase_project.writeJson(fullfile(workDir,'EXPORT',[exportName '_phW.json']),info);
end

function value = ternary(condition, yes, no)
if condition, value = yes; else, value = no; end
end
