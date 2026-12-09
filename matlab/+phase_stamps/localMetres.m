function [x, y] = localMetres(lon, lat, originLonLat)
%LOCALMETRES East and north offsets in metres from an origin.
%   [X, Y] = phase_stamps.localMetres(LON, LAT, ORIGINLONLAT) uses the
%   local tangent plane at ORIGINLONLAT = [lon lat] on a sphere of radius
%   6371 km, accurate to well below 1% over a few kilometres.
earthRadius = 6371000;
x = earthRadius * cosd(originLonLat(2)) * deg2rad(lon - originLonLat(1));
y = earthRadius * deg2rad(lat - originLonLat(2));
end
