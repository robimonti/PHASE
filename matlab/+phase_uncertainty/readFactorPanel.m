function panel = readFactorPanel(factor,first)
%READFACTORPANEL Read a column block of a temporary lower-triangular factor.
file = fullfile(factor.folder,sprintf('%d.bin',first));
stream = fopen(file,'r');
if stream < 0
    error('PHASE:CovarianceScratch','Cannot read temporary covariance panel %s.',file);
end
cleanup = onCleanup(@() fclose(stream));
rows = factor.size-first+1;
cols = min(rows,factor.width);
[panel, count] = fread(stream,[rows cols],'double=>double');
if count ~= rows*cols
    error('PHASE:CovarianceScratch','Incomplete temporary covariance panel %s.',file);
end
end
