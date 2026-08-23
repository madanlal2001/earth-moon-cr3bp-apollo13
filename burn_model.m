function out = burn_model(dv_ms, alpha_deg, B, C)
% BURN_MODEL  Apply an impulsive corrective burn and evaluate entry conditions.
%
% Inputs
%   dv_ms     burn magnitude [m/s]
%   alpha_deg burn direction [deg], measured from the ROTATING-frame velocity
%             vector, rotated in-plane. alpha = 0 is prograde, 180 retrograde,
%             90 is normal (left of velocity, +z x v_hat).
%   B         pre-burn data from burn_model('setup',...)
%   C         constants
%
% Output struct
%   tEI_hr     entry interface epoch, measured from TLI [hr]
%   saving_hr  reduction in return time relative to the uncorrected case [hr]
%   gamma      inertial flight path angle at EI [deg]
%   vEI        inertial speed at EI [km/s]
%   reachesEI  logical
%
% Assumption: the burn is IMPULSIVE. A real service-propulsion or descent-
% stage burn of this magnitude lasts minutes; the impulsive model slightly
% overstates efficiency. That error is small compared with the planar-model
% error already present, so it is not the binding limitation.

if ischar(dv_ms) || isstring(dv_ms)
    out = setup(alpha_deg, B);   % burn_model('setup', Tbase, C)
    return
end

s = apply_impulse(dv_ms, alpha_deg, B, C);

opts = odeset('RelTol', C.relTol, 'AbsTol', C.absTol, ...
              'Events', @(t,ss) event_functions(t, ss, C));
[~,~,te,ye,ie] = ode113(@(t,ss) cr3bp_dynamics(t,ss,C), ...
                        [0 C.tMax - B.tBurn], s, opts);

k = find(ie == 3, 1, 'first');
if isempty(k)
    out = struct('tEI_hr',NaN,'saving_hr',NaN,'gamma',NaN,'vEI',NaN, ...
                 'reachesEI',false);
    return
end

tEI = te(k) + B.tBurn;
sEI = ye(k,:)';
out.tEI_hr    = tEI*C.TU/3600;
out.saving_hr = (B.tEI_base - tEI)*C.TU/3600;
out.gamma     = trajectory_solver('fpa', sEI, C);
% Earth-relative inertial speed, consistent with trajectory_solver's fpa().
out.vEI       = norm(sEI(3:4) + [-sEI(2); sEI(1) + C.mu])*C.VU;
out.reachesEI = true;
end

% =========================================================================
function B = setup(Tbase, C)
% Pre-compute the pre-burn state once. Called before any sweep or
% optimisation so the outbound leg is never re-integrated per evaluation.
%
% The TLI state MUST come from Tbase itself (Tbase.Y(1,:)), not be
% reconstructed from C.thetaTLI_deg/C.vTLI_kms. Those constants are only
% the STORED default baseline; when RUN.retarget = true, Tbase is solved
% from a freshly re-targeted [theta, v0] that generally differs from the
% stored constants, and rebuilding s0 from the stale constants would
% silently pair Tbase's tPeri/tEI_base with the wrong outbound leg.
B.tBurn    = Tbase.tPeri + C.pc2_dt_hr*3600/C.TU;
B.tEI_base = Tbase.tEI;

opts = odeset('RelTol', C.relTol, 'AbsTol', C.absTol);
s0 = Tbase.Y(1,:)';
[~, Y] = ode113(@(t,s) cr3bp_dynamics(t,s,C), [0 B.tBurn], s0, opts);
B.sBurn = Y(end,:)';
end

% =========================================================================
function s = apply_impulse(dv_ms, alpha_deg, B, C)
s  = B.sBurn;
v  = s(3:4);
vh = v/norm(v);
nh = [-vh(2); vh(1)];                 % +90 deg from velocity, in-plane
a  = deg2rad(alpha_deg);
s(3:4) = v + (dv_ms/1000/C.VU)*(cos(a)*vh + sin(a)*nh);
end
