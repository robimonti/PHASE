function report=assessAtmosphere(before,after,removed,lonlat,days,height,cfg)
%ASSESSATMOSPHERE Descriptive held-out checks, never an atmosphere truth test.
% No polynomial/trend is removed to improve these diagnostic scores.
if ~isequal(size(before),size(after),size(removed)) || size(before,1)~=size(lonlat,1) || size(before,2)~=numel(days)
    error('PHASE:AtmosphereShape','Atmospheric comparison arrays are not aligned.');
end
areas=phase_stamps.atmosphereAreas(cfg,lonlat,height);
n=numel(days);rows=NaN(n,7);counts=zeros(n,1);
for k=1:n
    valid=areas.validation & isfinite(before(:,k)) & isfinite(after(:,k)) & isfinite(height);
    counts(k)=nnz(valid);
    rows(k,1)=days(k);rows(k,6)=sqrt(mean(removed(isfinite(removed(:,k)),k).^2));
    if counts(k)<10,continue;end
    b=before(valid,k);a=after(valid,k);h=height(valid);
    rows(k,2)=1.4826*median(abs(b-median(b)));
    rows(k,3)=1.4826*median(abs(a-median(a)));
    rows(k,4)=correlation(b,h);rows(k,5)=correlation(a,h);
    rows(k,7)=sqrt(mean(a.^2))-sqrt(mean(b.^2));
end
usable=counts>=10 & (rows(:,2)>eps);
status='Insufficient evidence';
if any(usable)
    ratio=median(rows(usable,3)./rows(usable,2));
    if ratio<0.95,status='Lower dispersion on evaluation area';
    elseif ratio>1.05,status='Higher dispersion on evaluation area';
    else,status='Similar dispersion on evaluation area';end
end
% Changes in velocity and annual terms are sensitivity indicators only.
t=(double(days(:))-days(1))/365.25;
G=[ones(n,1) t];
if range(t)>=1,G=[G sin(2*pi*t) cos(2*pi*t)];end
changes=NaN(size(before,1),2);
for p=1:size(before,1)
    valid=isfinite(before(p,:)) & isfinite(after(p,:));
    if nnz(valid)<=size(G,2),continue;end
    coefficients=G(valid,:)\[before(p,valid)' after(p,valid)'];
    changes(p,1)=coefficients(2,2)-coefficients(2,1);
    if size(G,2)==4,changes(p,2)=hypot(coefficients(3,2),coefficients(4,2))-hypot(coefficients(3,1),coefficients(4,1));end
end
report=struct('status',status,'metrics',rows,'evaluationCounts',counts, ...
    'areas',areas,'changes',changes,'removed',removed,'days',days, ...
    'warnings',{areas.warnings},'interpretation', ...
    'Dispersion and height correlation are diagnostics. They do not prove preservation of real deformation; method differences are not one-sigma uncertainties.');
end
function r=correlation(a,b)
if std(a)==0||std(b)==0,r=NaN;else,c=corrcoef(a,b);r=c(1,2);end
end
