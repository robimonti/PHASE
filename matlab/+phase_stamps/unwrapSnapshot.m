function snapshot=unwrapSnapshot(series,detection)
%UNWRAPSNAPSHOT Bind a displayed detection to the exact source series.
digest=java.security.MessageDigest.getInstance('SHA-256');
fields={'pointId','lon','lat','velocity','timeDays','displacement'};
for k=1:numel(fields)
    value=series.(fields{k});
    digest.update(unicode2native(jsonencode(struct('field',fields{k}, ...
        'class',class(value),'size',size(value))),'UTF-8'));
    for first=1:131072:numel(value)
        block=value(first:min(first+131071,numel(value)));
        digest.update(typecast(block(:),'int8'));
    end
end
digest.update(typecast(double(detection.halfWavelengthMm),'int8'));
snapshot=struct('fingerprint',lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[])), ...
    'detection',detection);
end
