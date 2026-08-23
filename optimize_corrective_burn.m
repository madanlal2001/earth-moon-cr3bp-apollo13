function R = optimize_corrective_burn(B, C, verbose)
% OPTIMIZE_CORRECTIVE_BURN  Minimum-Delta-v corrective burn subject to an
% entry-corridor constraint and a return-time requirement.
%
% Requires C.gammaTarget_deg to already be set to the CURRENT baseline's
% emergent gamma_EI (main_apollo13.m does this at runtime right after
% solving the baseline; constants.m deliberately does not hard-code it -
% see constants.m).
%
% -------------------------------------------------------------------------
% PROBLEM STATEMENT
%
%   design variables   z = [dv (m/s), alpha (deg)]
%                      dv    burn magnitude
%                      alpha burn direction from the rotating-frame velocity
%                            vector (0 prograde, 90 normal, 180 retrograde)
%
%   minimise           dv
%
%   subject to         |gamma_EI - gamma_target| <= gamma_tol
%                      (t_EI_uncorrected - t_EI) >= minTimeSaving
%                      trajectory reaches the entry interface
%
% Physical meaning: the uncorrected free return already reaches a survivable
% entry, but takes ~139 h. The engineering question is the one the Apollo 13
% flight controllers actually faced - how little propellant buys a materially
% earlier return without pushing entry outside the corridor.
%
% -------------------------------------------------------------------------
% METHOD
%
% Nelder-Mead simplex (fminsearch, base MATLAB - no Optimization Toolbox)
% on a penalised objective:
%
%   J(z) = dv/dv_ref + W*p_gamma^2 + W*p_time^2
%
% with p_* the normalised constraint violations, zero when satisfied.
%
% Why a penalty rather than a constrained solver: fmincon would handle this
% directly but requires the Optimization Toolbox. The constraints are only
% two and smooth in the feasible neighbourhood, so a penalty with a weight
% study is adequate and keeps the project toolbox-free.
%
% Why Nelder-Mead rather than gradient descent: each objective evaluation is
% an ODE integration with event detection. Finite-difference gradients are
% noisy near the EI-crossing boundary, where the event either exists or does
% not. A derivative-free simplex is more robust here.
%
% KNOWN LIMITATION: a soft penalty does not enforce constraints exactly, for
% ANY finite W - it is a smooth relaxation, not an exact-penalty method, so
% it converges TOWARD the constraint boundary without a guarantee of landing
% on the feasible side. Confirmed in practice: at W = 5000, fminsearch lands
% dv = 179.42 m/s, alpha = 302.197 deg, saving = 5.9994 h - 0.0006 h (2.1 s)
% SHORT of the 6.0 h requirement, a genuine (if operationally tiny) violation,
% not a rounding artifact. This exact result has been confirmed against a
% real MATLAB console run (see REFERENCE RESULT below). Reporting it as
% "constraint satisfied" without qualification would be wrong; a POLISH
% stage (below) removes the ambiguity instead of hiding it.
%
% -------------------------------------------------------------------------
% WHY THIS IS BARELY AN "OPTIMISATION"
%
% With only two design variables [dv, alpha] and two active inequality
% constraints (corridor + minimum time saving), the minimum-dv point is, in
% practice, the INTERSECTION of the two constraint boundaries, not an
% interior stationary point of a smooth trade-off. dv increases monotonically
% with alpha along the corridor-feasible branch near alpha ~ 302 deg, so
% "minimise dv subject to both constraints" collapses to "find the alpha on
% that branch where the time constraint is exactly met" - a 1-D root find in
% alpha, dressed up as a 2-D optimisation. fminsearch still does useful work
% here (locating the feasible branch from a poor start, handling the
% non-smooth EI-existence boundary), but the result should be read as a
% constrained root, not evidence of a rich Pareto trade-off. Freeing the
% burn epoch as a third design variable would open a genuine 2-D trade
% surface (dv vs. epoch, at fixed alpha-on-boundary); that is not implemented
% here and is left as a documented extension rather than an invented result.
%
% -------------------------------------------------------------------------
% REFERENCE RESULT
%
% NUMERICAL OPTIMIZER RESULT (raw fminsearch output) - CONFIRMED against an
% actual MATLAB console run of RUN.optimise = true:
%
%   dv     = 179.42 m/s
%   alpha  = 302.197 deg
%   gamma  = -6.894 deg    (on the corridor boundary)
%   saving = 5.9994 hr     (baseline ~139.03 hr, t_EI ~133.03 hr)
%
% saving = 5.9994 hr is 0.0006 hr (2.1 s) SHORT of the 6.0 hr requirement.
% This is a genuine, if operationally tiny, constraint violation - not a
% rounding artifact - and is the expected behaviour of a finite-weight
% quadratic penalty on an active constraint (see KNOWN LIMITATION above).
% It must not be reported as "satisfied" as-is.
%
% EXACT-CONSTRAINT-SATISFACTION RESULT (after the POLISH stage below) -
% reproduced independently in a Python (scipy) port of this exact model
% using the corrected Earth-relative FPA and the runtime-computed corridor
% centre; NOT YET confirmed against a MATLAB run of this specific polish
% code (it is new in this revision):
%
%   dv     = 179.76 m/s   (+0.34 m/s over the raw optimizer output)
%   alpha  = 302.198 deg  (+0.001 deg)
%   gamma  = -6.894 deg   (unchanged, still on the corridor boundary)
%   saving = 6.010 hr     (>= 6.0 hr by construction, see POLISH_MARGIN_HR)
%
% PRACTICAL/ENGINEERING INTERPRETATION: 2.1 seconds of return-time margin,
% against a multi-day trajectory and a burn-execution/navigation error
% budget that dwarfs it, is not operationally meaningful. The polish exists
% because the constraint was STATED as saving >= 6.0 hr, and reporting a
% number that fails that exact test as "satisfied" would be dishonest
% regardless of how small the shortfall is - not because 2.1 s of margin
% matters physically.
%
% Four fminsearch starting simplices were tried on the raw (pre-polish)
% problem: two converge to the point above, one (alpha ~ 305 deg) diverges
% off the feasible branch (does not reach EI, illustrating the fragility
% noted above), one (alpha ~ 121 deg) finds the OTHER corridor-feasible
% branch at dv = 0, which trivially satisfies the corridor but never
% satisfies the time-saving constraint - it is not a useful corrective burn,
% only a demonstration that the branch exists.
% -------------------------------------------------------------------------

if nargin < 3, verbose = true; end

dvRef = 200;    % scaling only - makes the objective O(1)
W     = 5000;   % penalty weight, selected by the study below

obj = @(z) penalised_objective(z, B, C, dvRef, W);

% Starting point. The feasible branch near alpha ~ 302 deg is found by
% inspecting the sweep; starting far from it can converge to the mirror
% branch near alpha ~ 121 deg, which restores the corridor but DELAYS the
% return. Both are corridor-feasible; only one shortens the trip.
z0 = [180; 302.2];

opts = optimset('Display','off','TolX',1e-8,'TolFun',1e-12, ...
                'MaxIter',2000,'MaxFunEvals',4000);
[zOpt, Jopt, flag, output] = fminsearch(obj, z0, opts);

% --- NUMERICAL OPTIMIZER result: raw fminsearch output, before polish.
R.dv_ms_raw     = zOpt(1);
R.alpha_deg_raw = mod(zOpt(2), 360);
R.J             = Jopt;
R.exitflag      = flag;
R.nfev          = output.funcCount;
R.W             = W;

R.eval_raw    = burn_model(R.dv_ms_raw, R.alpha_deg_raw, B, C);
R.gammaOK_raw = abs(R.eval_raw.gamma - C.gammaTarget_deg) <= C.gammaTol_deg + 1e-6;
% Exact test, no slack: this is the test whose "satisfied" verdict must be
% trustworthy, so it must not be loosened to paper over a genuine shortfall.
R.timeOK_raw  = R.eval_raw.saving_hr >= C.minTimeSaving_hr;

% -------------------------------------------------------------------------
% POLISH: both constraints (corridor + time saving) are active at the
% fminsearch optimum, so driving them to EXACT (margined) satisfaction is a
% genuine 2x2 root-find in [dv, alpha] - the same damped-Newton, finite-
% difference-Jacobian, backtracking-line-search pattern already used for
% baseline targeting in trajectory_solver.m's target_freereturn, applied
% here as a final polish rather than as a new/different method. This is not
% a change of methodology; it is the natural conclusion of the "constrained
% root, not a free trade-off" characterisation above.
%
% A small POSITIVE time margin is targeted (not exact equality), so the
% polished result clears the requirement with deliberate room to spare
% rather than landing exactly on a boundary that floating-point or solver
% residual could tip either side of.
% -------------------------------------------------------------------------
POLISH_MARGIN_HR = 0.01;   % 36 s margin, well above the 2.1 s raw shortfall

% Boundary on whichever side of the corridor the raw optimum actually sits.
gammaBoundary = C.gammaTarget_deg + ...
    sign(R.eval_raw.gamma - C.gammaTarget_deg)*C.gammaTol_deg;
targetSaving  = C.minTimeSaving_hr + POLISH_MARGIN_HR;

z  = [R.dv_ms_raw; R.alpha_deg_raw];
Fz = polish_residual(z, B, C, gammaBoundary, targetSaving);
h  = [0.01; 0.001];   % [m/s; deg] finite-difference steps
polishOK = false;
for it = 1:30
    if norm(Fz) < 1e-8, polishOK = true; break; end
    J = zeros(2);
    for k = 1:2
        zp = z;  zp(k) = zp(k) + h(k);
        J(:,k) = (polish_residual(zp, B, C, gammaBoundary, targetSaving) - Fz)/h(k);
    end
    if rcond(J) < 1e-14
        warning('optimize_corrective_burn:polishSingular', ...
                'near-singular polish Jacobian; keeping best iterate');
        break
    end
    dz = -J\Fz;  lam = 1;  ok = false;
    for ls = 1:25
        zt = z + lam*dz;  Ft = polish_residual(zt, B, C, gammaBoundary, targetSaving);
        if norm(Ft) < norm(Fz), z = zt;  Fz = Ft;  ok = true;  break; end
        lam = lam/2;
    end
    if ~ok
        warning('optimize_corrective_burn:polishStall', ...
                'polish line search stalled; keeping best iterate');
        break
    end
end
R.polishIters    = it;
R.polishConverged = polishOK;
R.polishResidual = Fz;

if ~polishOK
    warning('optimize_corrective_burn:polishIncomplete', ...
            'polish did not fully converge; falling back to raw fminsearch result');
    z = [R.dv_ms_raw; R.alpha_deg_raw];
end

% --- EXACT-CONSTRAINT-SATISFACTION result: this is what callers should use.
R.dv_ms     = z(1);
R.alpha_deg = mod(z(2), 360);

R.eval    = burn_model(R.dv_ms, R.alpha_deg, B, C);
R.gammaOK = abs(R.eval.gamma - C.gammaTarget_deg) <= C.gammaTol_deg + 1e-6;
R.timeOK  = R.eval.saving_hr >= C.minTimeSaving_hr;   % exact test, no slack

if verbose
    fprintf('   NUMERICAL OPTIMIZER (raw fminsearch, %d evaluations, exitflag %d):\n', ...
            R.nfev, flag);
    fprintf('     dv=%.3f m/s  alpha=%.4f deg  gamma=%.4f deg  saving=%.4f hr\n', ...
            R.dv_ms_raw, R.alpha_deg_raw, R.eval_raw.gamma, R.eval_raw.saving_hr);
    fprintf('     time constraint (exact test): %s (shortfall %.2e hr = %.3f s if any)\n', ...
            ternary(R.timeOK_raw,'satisfied','VIOLATED'), ...
            max(0, C.minTimeSaving_hr - R.eval_raw.saving_hr), ...
            max(0, C.minTimeSaving_hr - R.eval_raw.saving_hr)*3600);
    fprintf('   POLISH (damped Newton, %d iterations, converged=%d, ||F||=%.2e):\n', ...
            R.polishIters, R.polishConverged, norm(R.polishResidual));
    fprintf('     dv    = %8.3f m/s\n', R.dv_ms);
    fprintf('     alpha = %8.4f deg\n', R.alpha_deg);
    fprintf('     gamma = %8.4f deg   (constraint %s)\n', R.eval.gamma, ...
            ternary(R.gammaOK,'satisfied','VIOLATED'));
    fprintf('     saving= %8.4f hr    (constraint %s, exact test)\n', R.eval.saving_hr, ...
            ternary(R.timeOK,'satisfied','VIOLATED'));
end
end

% =========================================================================
function J = penalised_objective(z, B, C, dvRef, W)
dv = z(1);  alpha = z(2);
if dv < 0, J = 1e6; return; end

r = burn_model(dv, alpha, B, C);
if ~r.reachesEI, J = 1e6; return; end

pGamma = max(0, abs(r.gamma - C.gammaTarget_deg) - C.gammaTol_deg)/C.gammaTol_deg;
pTime  = max(0, C.minTimeSaving_hr - r.saving_hr)/C.minTimeSaving_hr;

J = dv/dvRef + W*pGamma^2 + W*pTime^2;
end

% =========================================================================
function F = polish_residual(z, B, C, gammaBoundary, targetSaving)
% Residual driven to zero by the polish: exact (margined) satisfaction of
% BOTH active constraints simultaneously, in [dv, alpha].
if z(1) < 0, F = [1e3; 1e3]; return; end
r = burn_model(z(1), z(2), B, C);
if ~r.reachesEI, F = [1e3; 1e3]; return; end
F = [r.gamma - gammaBoundary; r.saving_hr - targetSaving];
end

% =========================================================================
function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
