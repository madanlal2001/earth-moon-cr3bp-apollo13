function ds = cr3bp_dynamics(~, s, C)
% CR3BP_DYNAMICS  Planar circular restricted three-body equations of motion.
%
% State s = [x; y; vx; vy] in the rotating, barycentric, nondimensional
% frame. Primary (Earth) at (-mu,0), secondary (Moon) at (1-mu,0).
%
% Assumptions:
%   - both primaries move on a circular orbit about their common barycentre
%   - spacecraft mass is negligible
%   - motion is planar
%   - no solar gravity, no non-spherical terms, no radiation pressure
% The system is autonomous, hence the ignored time argument.
%
% The Coriolis terms (+2*vy in x, -2*vx in y) follow from omega = +z_hat.
% Getting these signs wrong produces a trajectory that looks plausible but
% conserves nothing - the Jacobi drift check in engineering_analysis.m is
% the fastest way to catch it.

mu = C.mu;
x  = s(1);  y = s(2);  vx = s(3);  vy = s(4);

d1 = hypot(x + mu,     y);      % distance to Earth
d2 = hypot(x - 1 + mu, y);      % distance to Moon

ds = [ vx;
       vy;
        2*vy + x - (1-mu)*(x+mu)/d1^3 - mu*(x-1+mu)/d2^3;
       -2*vx + y - (1-mu)*y    /d1^3 - mu*y        /d2^3 ];
end
