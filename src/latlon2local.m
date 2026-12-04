function [x, y, z] = latlon2local(lat, lon, alt, origin)
%LATLON2LOCAL  Geodetic (WGS84) to local East-North-Up Cartesian coordinates, in metres.
%
%  [x, y, z] = latlon2local(lat, lon, alt, origin)
%
%    lat, lon  geodetic latitude / longitude, degrees (scalars or equal-size arrays)
%    alt       ellipsoidal height, m (use 0 for ground-level mills / constraint centres)
%    origin    [lat0 lon0 alt0]  local origin (KSC network: SW corner [28.2955560 -80.9352780 0])
%    x = East, y = North, z = Up relative to origin.
%
%  Implementation: WGS84 geodetic -> ECEF -> rotation into the tangent plane at the origin
%  (identical to geodetic2enu). Self-contained: no Mapping Toolbox needed.
%
%  Validation (2026-12-04): reproduces the local coordinates logged by the retrieval to <1 m:
%    IAT (28.518303, -80.656994)         -> (27240, 24717) m
%    radar max-dBZ 6/6/22 (28.479893, -80.662582) -> (26703, 20459) m
%    FM27 x = 39965 m (half of the 79930 m domain at Domain_Expansion = 2), FM01 y = 45255 m.
%  Spherical/flat-earth approximations differ by tens of metres; do not substitute them.

    a  = 6378137.0;            % WGS84 semi-major axis, m
    f  = 1/298.257223563;      % WGS84 flattening
    e2 = f*(2 - f);

    if numel(origin) < 3; origin(3) = 0; end
    if isempty(alt); alt = 0; end

    [X,  Y,  Z ] = geodetic2ecef_local(lat, lon, alt, a, e2);
    [X0, Y0, Z0] = geodetic2ecef_local(origin(1), origin(2), origin(3), a, e2);
    dX = X - X0;  dY = Y - Y0;  dZ = Z - Z0;

    la0 = deg2rad(origin(1));  lo0 = deg2rad(origin(2));
    x = -sin(lo0).*dX + cos(lo0).*dY;
    y = -sin(la0).*cos(lo0).*dX - sin(la0).*sin(lo0).*dY + cos(la0).*dZ;
    z =  cos(la0).*cos(lo0).*dX + cos(la0).*sin(lo0).*dY + sin(la0).*dZ;
end

function [X, Y, Z] = geodetic2ecef_local(lat, lon, h, a, e2)
    la = deg2rad(lat);  lo = deg2rad(lon);
    N  = a ./ sqrt(1 - e2.*sin(la).^2);
    X  = (N + h).*cos(la).*cos(lo);
    Y  = (N + h).*cos(la).*sin(lo);
    Z  = (N.*(1 - e2) + h).*sin(la);
end
