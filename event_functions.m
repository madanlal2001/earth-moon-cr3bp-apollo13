function [val, ist, dir] = event_functions(~, s, C)
% EVENT_FUNCTIONS  ode113 event definitions.
%
%   1 pericynthion   d/dt|r_moon|  = 0, minimum       (non-terminal)
%   2 Earth perigee  d/dt|r_earth| = 0, minimum       (non-terminal)
%   3 entry interface  |r_earth| = rEI, inbound       (non-terminal)
%   4 Earth impact                                     TERMINAL
%   5 lunar impact                                     TERMINAL
%
% direction = +1 on the dot-product events selects minima rather than
% maxima. Events 1 and 2 fire on both outbound and inbound legs, so callers
% must filter by time (see trajectory_solver.m).

r1 = [s(1) + C.mu;     s(2)];
r2 = [s(1) - 1 + C.mu; s(2)];
v  = s(3:4);

val = [ r1'*v; ...
        r2'*v; ...
        norm(r1) - C.rEI; ...
        norm(r1) - C.rImp; ...
        norm(r2) - C.rMoon ];

% NOTE ordering: val(1) is Earth perigee, val(2) is pericynthion.
val = [val(2); val(1); val(3); val(4); val(5)];

ist = [0; 0; 0; 1; 1];
dir = [1; 1; -1; -1; -1];
end
