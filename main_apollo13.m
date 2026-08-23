%% MAIN_APOLLO13  Circumlunar free-return / abort trajectory study

clear; close all; clc;

%% ------------------------------- config ---------------------------------
RUN.retarget    = false;   % re-solve the baseline (slow) instead of stored soln
RUN.animation   = true;    % MODE 1 - presentation animation (default)
RUN.analysis    = true;    % MODE 2 - engineering plots + validation
RUN.tolStudy    = true;    % tolerance sensitivity table
RUN.sweep       = false;   % full (dv, alpha) sweep - a few minutes
RUN.optimise    = true;    % minimum-dv corrective burn

ANIM.nFrames  = 1000;
ANIM.pause    = 0.0001;
ANIM.trail    = true;
ANIM.save     = false;
ANIM.format   = 'mp4';     % 'mp4' or 'gif'
ANIM.filename = 'apollo13_mission';
ANIM.width    = 1180;
ANIM.height   = 760;

C = constants();

fprintf('===========================================================\n');
fprintf(' Circumlunar free-return / abort study - planar CR3BP\n');
fprintf(' mu = %.9f   LU = %.0f km   TU = %.1f s   VU = %.5f km/s\n', ...
        C.mu, C.LU, C.TU, C.VU);
fprintf('===========================================================\n\n');

%% --------------------------- baseline solution --------------------------
if RUN.retarget
    fprintf('Targeting baseline free return...\n');
    z = trajectory_solver('target', C);
    thetaTLI = z(1);  vTLI = z(2);
else
    thetaTLI = deg2rad(C.thetaTLI_deg);
    vTLI     = C.vTLI_kms/C.VU;
end

s0 = trajectory_solver('tli', thetaTLI, vTLI, C);
T  = trajectory_solver('propagate', s0, C);

if isnan(T.tEI)
    error('baseline trajectory does not reach the entry interface');
end

fprintf('BASELINE FREE RETURN  [MODEL RESULT]\n');
fprintf('  TLI phase angle        %10.5f deg\n', rad2deg(thetaTLI));
fprintf('  TLI speed              %10.5f km/s  (from %.0f km circular orbit)\n', ...
        vTLI*C.VU, C.hPark);
fprintf('  pericynthion altitude  %10.2f km   at MET %7.3f hr\n', ...
        T.hPeri, T.tPeri*C.TU/3600);
fprintf('  return vacuum perigee  %10.2f km\n', T.hRet);
fprintf('  entry interface        %10.3f hr  (%.3f d)\n', ...
        T.tEI*C.TU/3600, T.tEI*C.TU/86400);
fprintf('  entry speed            %10.4f km/s\n', T.vEI);
fprintf('  entry flight path ang  %10.3f deg\n', T.gammaEI);
fprintf('  Jacobi drift           %10.3e\n\n', T.CjDrift);


fprintf(['  NOTE: gamma_EI is not targeted; it is an emergent result.\n' ...
         '  For context only, the Apollo entry corridor was about -6.5 deg.\n' ...
         '  That historical figure is NOT used anywhere in the computation.\n\n']);

% --- corridor centre, defined self-consistently from THIS baseline run.
% See constants.m: this is deliberately not a hard-coded constant so it
% can never go stale relative to whatever baseline was actually solved
% (stored solution or freshly retargeted).
C.gammaTarget_deg = T.gammaEI;
fprintf('  corridor centre set to this run''s baseline gamma_EI = %.4f deg\n\n', ...
        C.gammaTarget_deg);

%% --------------------------- MODE 1: animation --------------------------
if RUN.animation
    fprintf('MODE 1 - mission animation\n');
    mission_animation(T, C, ANIM);
end

%% --------------------------- MODE 2: analysis ---------------------------
if RUN.analysis
    fprintf('\nMODE 2 - engineering analysis\n');
    V = engineering_analysis(T, C, RUN.tolStudy); 
end

%% --------------------------- corrective burn ----------------------------
B = burn_model('setup', T, C);

if RUN.sweep
    fprintf('\nCORRECTIVE BURN PARAMETER SWEEP\n');
    S = parameter_sweep(B, C);
end

if RUN.optimise
    fprintf('\nCORRECTIVE BURN OPTIMISATION\n');
    fprintf('  minimise dv subject to |gamma - %.3f| <= %.2f deg and\n', ...
            C.gammaTarget_deg, C.gammaTol_deg);
    fprintf('  return-time saving >= %.1f hr\n', C.minTimeSaving_hr);
    R = optimize_corrective_burn(B, C, true);

    % independent verification: re-integrate the POLISHED optimum from
    % scratch at a tighter tolerance and confirm the entry conditions
    % reproduce.
    Cv = C;  Cv.relTol = 1e-13;  Cv.absTol = 1e-13;
    Bv = burn_model('setup', T, Cv);
    rv = burn_model(R.dv_ms, R.alpha_deg, Bv, Cv);

    fprintf('\nOPTIMISED CORRECTIVE BURN  [MODEL RESULT]\n');
    fprintf('  --- (1) NUMERICAL OPTIMIZER RESULT (raw fminsearch) ---\n');
    fprintf('  burn magnitude         %10.3f m/s\n', R.dv_ms_raw);
    fprintf('  burn direction         %10.4f deg from velocity\n', R.alpha_deg_raw);
    fprintf('  return time saved      %10.4f hr  (required >= %.1f hr)\n', ...
            R.eval_raw.saving_hr, C.minTimeSaving_hr);
    fprintf('  time constraint        %s (exact test, no slack)\n', ...
            tern(R.timeOK_raw,'satisfied','VIOLATED - genuine shortfall, not rounding'));
    fprintf('  --- (2) EXACT-CONSTRAINT-SATISFACTION RESULT (after Newton polish) ---\n');
    fprintf('  burn epoch             pericynthion + %.1f hr\n', C.pc2_dt_hr);
    fprintf('  burn magnitude         %10.3f m/s\n', R.dv_ms);
    fprintf('  burn direction         %10.4f deg from velocity\n', R.alpha_deg);
    fprintf('  entry interface        %10.3f hr  (baseline %.3f hr)\n', ...
            R.eval.tEI_hr, T.tEI*C.TU/3600);
    fprintf('  return time saved      %10.3f hr\n', R.eval.saving_hr);
    fprintf('  entry speed            %10.4f km/s\n', R.eval.vEI);
    fprintf('  entry flight path ang  %10.4f deg\n', R.eval.gamma);
    fprintf('  corridor constraint    %s\n', tern(R.gammaOK,'satisfied','VIOLATED'));
    fprintf('  time constraint        %s (exact test, no slack)\n', tern(R.timeOK,'satisfied','VIOLATED'));
    fprintf('  verification @1e-13    t_EI %.4f hr, gamma %.4f deg (deltas %.2e hr, %.2e deg)\n', ...
            rv.tEI_hr, rv.gamma, abs(rv.tEI_hr-R.eval.tEI_hr), abs(rv.gamma-R.eval.gamma));

    fprintf(['\n  --- (3) PRACTICAL/ENGINEERING INTERPRETATION ---\n' ...
             '  The raw optimizer result was %.1f s short of the stated 6.0 hr\n' ...
             '  requirement - a genuine, if operationally tiny, violation of a soft\n' ...
             '  quadratic penalty''s inherent limit, not a rounding artifact. That\n' ...
             '  margin is operationally meaningless against a multi-day mission and\n' ...
             '  a burn-execution/navigation error budget that dwarfs it, but the\n' ...
             '  constraint was STATED as an exact inequality, so it is reported and\n' ...
             '  polished as one. The polished solution sits ON the corridor boundary\n' ...
             '  by construction (this is what minimising Delta-v against an active\n' ...
             '  inequality constraint does), which leaves no dispersion margin - and\n' ...
             '  this model shows a 0.5 m/s TLI error alone can move gamma by tens of\n' ...
             '  degrees. A flight-usable solution would add a margin term or optimise\n' ...
             '  for corridor-centre targeting instead of pure dv minimisation.\n'], ...
            max(0, C.minTimeSaving_hr - R.eval_raw.saving_hr)*3600);
end

fprintf('\ndone.\n');

%% ------------------------------ helper ----------------------------------
function s = tern(c,a,b)
if c, s = a; else, s = b; end
end
