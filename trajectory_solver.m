function varargout = trajectory_solver(mode, varargin)
% TRAJECTORY_SOLVER  Baseline free-return targeting and propagation.
%
% Usage:
%   s0   = trajectory_solver('tli', theta, v0, C)
%   T    = trajectory_solver('propagate', s0, C)
%   x    = trajectory_solver('target', C)          % re-run the solver
%   g    = trajectory_solver('fpa', s, C)
%
% Split into one file with a mode switch rather than five small files so the
% project stays easy to read. Each branch is a few lines.

switch lower(mode)
    case 'tli',       varargout{1} = tli_state(varargin{:});
    case 'propagate', varargout{1} = propagate(varargin{:});
    case 'target',    varargout{1} = target_freereturn(varargin{:});
    case 'fpa',       varargout{1} = fpa(varargin{:});
    otherwise, error('unknown mode %s', mode);
end
end

% =========================================================================
function s0 = tli_state(theta, v0, C)
% Post-TLI state in the rotating frame.
%
% Position: on a circle of radius rPark about Earth at phase theta measured
% from the Earth-Moon (+x) direction.
% Velocity: prograde in the INERTIAL frame with magnitude v0, converted to
% the rotating frame by v_rot = v_inertial - omega x r.
%
% The vector r in the Coriolis correction is measured from the BARYCENTRE,
% not from Earth. Using the Earth-relative vector is the classic sign error
% here and produces a trajectory that misses the Moon entirely.

x = -C.mu + C.rPark*cos(theta);
y =         C.rPark*sin(theta);

vx_in = -v0*sin(theta);
vy_in =  v0*cos(theta);

% omega x r = [-y; x]
s0 = [x; y; vx_in + y; vy_in - x];
end

% =========================================================================
function T = propagate(s0, C)
% Integrate to the first entry-interface crossing after pericynthion and
% return a struct of trajectory data and key events.

opts = odeset('RelTol', C.relTol, 'AbsTol', C.absTol, ...
              'Events', @(t,s) event_functions(t, s, C));
[t, Y, te, ye, ie] = ode113(@(t,s) cr3bp_dynamics(t,s,C), [0 C.tMax], s0, opts);

T.te = te;  T.ye = ye;  T.ie = ie;
T.impactEarth = any(ie == 4);
T.impactMoon  = any(ie == 5);

% --- pericynthion: first type-1 event
T.tPeri = NaN; T.hPeri = NaN; T.sPeri = [];
k = find(ie == 1, 1, 'first');
if ~isempty(k)
    T.tPeri = te(k);
    T.sPeri = ye(k,:)';
    T.hPeri = hypot(ye(k,1)-1+C.mu, ye(k,2))*C.LU - C.RM;
end

% --- return vacuum perigee: first type-2 event after pericynthion
T.tRet = NaN; T.hRet = NaN;
if ~isnan(T.tPeri)
    k2 = find(ie == 2 & te > T.tPeri, 1, 'first');
    if ~isempty(k2)
        T.tRet = te(k2);
        T.hRet = hypot(ye(k2,1)+C.mu, ye(k2,2))*C.LU - C.RE;
    end
end

% --- entry interface crossing after pericynthion
T.tEI = NaN; T.vEI = NaN; T.gammaEI = NaN; T.sEI = [];
if ~isnan(T.tPeri)
    k3 = find(ie == 3 & te > T.tPeri, 1, 'first');
    if ~isempty(k3)
        T.tEI = te(k3);
        T.sEI = ye(k3,:)';
        % Earth-relative inertial speed, consistent with fpa() above.
        T.vEI = norm(T.sEI(3:4) + [-T.sEI(2); T.sEI(1) + C.mu])*C.VU;
        T.gammaEI = fpa(T.sEI, C);
    end
end

% --- full (debug) history, including any post-EI ballistic swing-by.
% There is no atmosphere model past the entry interface, so anything
% after tEI is NOT a physical atmospheric-entry trajectory - kept only
% for numerical inspection, never plotted or reported by default.
T.tFull = t;  T.YFull = Y;

% --- truncate the primary mission history to the entry interface. The
% vacuum return perigee (40 km, deliberately below the 122 km EI) means
% the ballistic trajectory does NOT impact the Earth's physical surface
% and would otherwise coast for up to tMax (15 days) with no physical
% meaning past EI. All default plots/animation use T.t / T.Y, so they
% terminate at EI automatically.
if ~isnan(T.tEI)
    kEnd = find(t <= T.tEI, 1, 'last');
    t = t(1:kEnd);  Y = Y(1:kEnd,:);
end
T.t = t;  T.Y = Y;

% --- Jacobi constant, conserved exactly in the CR3BP.
% Any drift is pure integration error, not physics. Computed only over
% the mission-relevant [0, tEI] segment (see truncation above), so this
% is the number that should be quoted as the validation figure.
d1 = hypot(Y(:,1)+C.mu, Y(:,2));
d2 = hypot(Y(:,1)-1+C.mu, Y(:,2));
U  = 0.5*(Y(:,1).^2 + Y(:,2).^2) + (1-C.mu)./d1 + C.mu./d2;
T.Cj = 2*U - (Y(:,3).^2 + Y(:,4).^2);
T.CjDrift = max(abs(T.Cj - T.Cj(1)));
end

% =========================================================================
function g = fpa(s, C)
% Inertial flight path angle [deg], positive outbound, EARTH-RELATIVE.
%
% r is measured from Earth (rho = [x+mu; y], since Earth sits at (-mu,0)
% in the rotating frame). The matching inertial velocity is NOT v_rot +
% omega x r_barycentric - that is the spacecraft's inertial velocity
% about the BARYCENTRE, and dotting it with an Earth-relative position
% mixes frames. Earth itself orbits the barycentre in the inertial frame,
% so the correct Earth-relative inertial velocity is v_rot + omega x rho,
% using the same Earth-relative position vector rho as r:
%   omega x rho = [-rho_y; rho_x] = [-s(2); s(1)+C.mu]
% (this matches the derivation already used in mission_animation.m).
r = [s(1) + C.mu; s(2)];
v = s(3:4) + [-s(2); s(1) + C.mu];
g = asind( (r'*v)/(norm(r)*norm(v)) );
end

% =========================================================================
function x = target_freereturn(C)
% Two-parameter shooting: design variables [theta; v0], residuals
% [pericynthion altitude error; return vacuum perigee error].
%
% Why shooting rather than a patched-conic solution: the CR3BP free return
% departs from the conic estimate by hundreds of km at pericynthion, so the
% conic can only ever be a seed. Two unknowns against two constraints keeps
% the Jacobian 2x2 and finite differences cheap.
%
% Why the grid scan: the residual surface is badly non-convex. Nearby seeds
% give lunar impact or escape and an unseeded Newton usually diverges. The
% solution sits near theta = 227.6 deg - do NOT narrow the scan window
% without checking it still brackets that.

res = @(z) residual(z, C);

ths = deg2rad(linspace(205, 265, 25));
vs  = linspace(10.90, 11.05, 16)/C.VU;

best = inf;  x = [ths(1); vs(1)];
for i = 1:numel(ths)
    for j = 1:numel(vs)
        n = norm(res([ths(i); vs(j)]));
        if n < best, best = n;  x = [ths(i); vs(j)]; end
    end
    fprintf('   scan %2d/%2d   best ||F|| = %.3e\n', i, numel(ths), best);
end

% damped Newton with forward-difference Jacobian
F = res(x);
h = [1e-6; 1e-7];
for it = 1:50
    if norm(F) < 1e-11, break; end
    J = zeros(2);
    for k = 1:2
        xp = x;  xp(k) = xp(k) + h(k);
        J(:,k) = (res(xp) - F)/h(k);
    end
    if rcond(J) < 1e-14
        warning('trajectory_solver:singular','near-singular Jacobian');
        break
    end
    dx = -J\F;  lam = 1;  ok = false;
    for ls = 1:25
        xt = x + lam*dx;  Ft = res(xt);
        if norm(Ft) < norm(F), x = xt; F = Ft; ok = true; break; end
        lam = lam/2;
    end
    if ~ok
        warning('trajectory_solver:stall','line search stalled');
        break
    end
    fprintf('   newton %2d   ||F|| = %.4e\n', it, norm(F));
end
end

% =========================================================================
function F = residual(z, C)
if z(2) <= 0, F = [1e3; 1e3]; return; end
T = propagate(tli_state(z(1), z(2), C), C);
if isnan(T.hPeri) || T.impactMoon, F = [1e3; 1e3]; return; end
if isnan(T.hRet)
    F = [(T.hPeri - C.hPeriTarget)/C.LU; 1e3];  return
end
F = [(T.hPeri - C.hPeriTarget)/C.LU;
     (T.hRet  - C.hRetTarget )/C.LU];
end
