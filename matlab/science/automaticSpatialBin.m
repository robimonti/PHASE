function width = automaticSpatialBin(xy)
%AUTOMATICSPATIALBIN Distance bin of the 2D empirical covariance [m].
%   Median nearest-neighbour distance, limited so that the largest distance
%   is covered by 16 to 100 bins.
n = size(xy,1); nearest = inf(n,1);
for i = 1:n
    d = hypot(xy(:,1)-xy(i,1), xy(:,2)-xy(i,2)); d(d==0) = inf; nearest(i) = min(d);
end
extent = hypot(range(xy(:,1)), range(xy(:,2)));
width = min(max(median(nearest), extent/100), extent/16);
end
