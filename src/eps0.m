function e = eps0()
%EPS0  Vacuum permittivity used by the point-charge model (F/m).
%  Single source of truth for the constant (was repeated as 8.854e-12 in six files).
%  Value deliberately kept at 8.854e-12 so results stay identical to all logged runs;
%  the CODATA value is 8.8541878128e-12 (relative difference ~2e-5).
    e = 8.854e-12;
end
