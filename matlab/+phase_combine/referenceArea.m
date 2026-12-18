function area = referenceArea(model)
%REFERENCEAREA Return a model's reference, including legacy circular metadata.
if isfield(model,'referenceArea') && isstruct(model.referenceArea)
    area = model.referenceArea;
elseif all(isfinite(model.referenceLonLat)) && isfinite(model.referenceRadius)
    area = struct('type','circle','centerLonLat',model.referenceLonLat,'radiusM',model.referenceRadius);
else
    area = struct('type','unknown');
end
end
