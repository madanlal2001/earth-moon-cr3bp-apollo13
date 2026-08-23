function C = constants()
% CONSTANTS  Physical constants, nondimensionalisation and model settings.
%
% Nondimensional CR3BP units:
%   length LU = Earth-Moon mean separation
%   time   TU chosen so the mean motion n = 1
%   mass   ratio mu = m_moon/(m_earth+m_moon)
% In this scaling Earth sits at (-mu,0), Moon at (1-mu,0), both fixed in the
% rotating frame.

% --- gravitational parameters [km^3/s^2], conventional DE-series values
C.muE = 398600.4418;
C.muM = 4902.800066;

% --- body radii [km]
C.RE = 6378.137;
C.RM = 1737.4;

% --- Earth-Moon mean separation [km]
C.LU = 384400;

% --- derived scaling
C.mu = C.muM/(C.muE + C.muM);
C.TU = sqrt(C.LU^3/(C.muE + C.muM));
C.VU = C.LU/C.TU;

% --- mission reference altitudes [km]
C.hPark = 185;      % circular parking orbit altitude before TLI
C.hEI   = 122;      % entry interface altitude (standard Apollo definition)

% --- nondimensional radii
C.rPark  = (C.RE + C.hPark)/C.LU;
C.rEI    = (C.RE + C.hEI)/C.LU;
C.rImp   = C.RE/C.LU;
C.rMoon  = C.RM/C.LU;

% --- lunar sphere of influence [km], Laplace radius r_SOI = a*(m2/m1)^(2/5)
C.rSOI = C.LU*(C.muM/C.muE)^(2/5);

% --- integration horizon [nondim]
C.tMax = 15*86400/C.TU;

% --- solver tolerances. Tight because the state changes fast at
%     pericynthion and the entry flight path angle is extremely sensitive
%     to the state there (see README, sensitivity discussion).
C.relTol = 1e-12;
C.absTol = 1e-12;

% --- targeting objectives for the baseline free return [km]
C.hPeriTarget = 250;   % pericynthion altitude
C.hRetTarget  = 40;    % return VACUUM perigee altitude.
                       % Deliberately below the 122 km entry interface:
                       % real entry trajectories have vacuum perigee inside
                       % the atmosphere. Targeting 122 km makes the EI
                       % crossing tangential and event detection degenerate.

% --- stored converged baseline solution (see trajectory_solver.m)
%     A fresh double-precision Newton solve (RUN.retarget = true) converges
%     to ||F|| ~ 3e-13 (nondim), i.e. sub-millimetre pericynthion/return-
%     perigee errors - the Newton loop breaks once norm(F) < 1e-11. BUT the
%     7-significant-figure values stored below are a ROUNDED copy of that
%     solution, and this problem is sensitive enough (see README TLI-
%     dispersion table: sub-1-m/s changes move gamma by tens of degrees)
%     that rounding alone reopens a real residual: propagating exactly
%     these stored digits gives ||F|| ~ 1e-6 (nondim), i.e. a ~23 m
%     pericynthion-altitude miss and a ~388 m return-perigee miss - still an
%     excellent engineering result, just not the ~3e-13 figure that applies
%     only to the unrounded live solve. Do not quote "~3e-13" as the
%     residual of THIS stored baseline; see README Validation section.
C.thetaTLI_deg = 227.642657;
C.vTLI_kms     = 10.9619026;

% --- corrective burn model
C.pc2_dt_hr = 2.0;     % burn epoch, hours after pericynthion

% --- entry corridor constraint
% The corridor CENTRE is NOT set here. It is defined self-consistently as
% the baseline free return's own emergent gamma_EI, computed at runtime in
% main_apollo13.m (C.gammaTarget_deg = T.gammaEI) immediately after the
% baseline is solved/propagated - this is what keeps the constraint
% correct whether RUN.retarget is true or false, and avoids ever hard-
% coding a baseline result that goes stale the next time the model
% changes. For context only, the historical Apollo entry corridor was
% approximately -6.5 deg with a tolerance of order +/-1 deg; this code
% does not depend on that number anywhere.
C.gammaTol_deg    = 0.5;   % corridor half-width, deg

% --- return-time requirement used in the optimisation [hr]
C.minTimeSaving_hr = 6.0;
end
