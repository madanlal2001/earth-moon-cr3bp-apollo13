function V = engineering_analysis(T, C, doTolStudy)
% ENGINEERING_ANALYSIS  Mode 2: technical plots and numerical validation.
%
% Produces the diagnostic views deliberately kept out of the presentation
% animation: rotating frame, inertial frame, range and altitude histories,
% speed, and Jacobi-constant drift.
%
% Also reports the numerical evidence that the solution can be trusted:
%   - solver tolerances actually used
%   - Jacobi constant drift (exact invariant of the CR3BP, so drift is pure
%     integration error)
%   - event-detection consistency (residual of the event function at each
%     detected crossing; should be at machine-precision level)
%   - optional tolerance-sensitivity study

if nargin < 3, doTolStudy = false; end

t  = T.t;   Y = T.Y;
hr = t*C.TU/3600;
rE = hypot(Y(:,1)+C.mu,     Y(:,2))*C.LU;
rM = hypot(Y(:,1)-1+C.mu,   Y(:,2))*C.LU;
vI = hypot(Y(:,3) - Y(:,2), Y(:,4) + Y(:,1))*C.VU;

figure('Name','Engineering analysis','Color','w','Position',[100 80 1180 700]);

subplot(2,3,1); hold on; grid on; axis equal
plot(Y(:,1), Y(:,2), 'LineWidth',1.3,'Color',[0.10 0.31 0.61]);
plot(-C.mu,0,'o','MarkerFaceColor',[0.16 0.44 0.75],'MarkerEdgeColor','k');
plot(1-C.mu,0,'o','MarkerFaceColor',[0.55 0.55 0.55],'MarkerEdgeColor','k');
xlabel('x [LU]'); ylabel('y [LU]'); title('Rotating frame');

subplot(2,3,2); hold on; grid on; axis equal
ct = cos(t); st = sin(t);
plot(Y(:,1).*ct - Y(:,2).*st, Y(:,1).*st + Y(:,2).*ct, ...
     'LineWidth',1.2,'Color',[0.10 0.31 0.61]);
th = linspace(0,2*pi,300);
plot((1-C.mu)*cos(th),(1-C.mu)*sin(th),':','Color',[0.6 0.6 0.6]);
xlabel('X [LU]'); ylabel('Y [LU]'); title('Inertial frame (barycentric)');

subplot(2,3,3); hold on; grid on
plot(hr, rE,'LineWidth',1.3,'Color',[0.10 0.31 0.61]);
yline(C.LU,':'); xlabel('MET [hr]'); ylabel('geocentric range [km]');
title('Range history');

subplot(2,3,4); hold on; grid on
plot(hr, rM - C.RM,'LineWidth',1.3,'Color',[0.55 0.42 0.12]);
set(gca,'YScale','log'); xline(T.tPeri*C.TU/3600,'--');
xlabel('MET [hr]'); ylabel('lunar altitude [km]'); title('Lunar approach');

subplot(2,3,5); hold on; grid on
plot(hr, vI,'LineWidth',1.3,'Color',[0.76 0.15 0.18]);
xlabel('MET [hr]'); ylabel('inertial speed [km/s]'); title('Speed history');

subplot(2,3,6); hold on; grid on
plot(hr, T.Cj - T.Cj(1),'LineWidth',1.1,'Color',[0.2 0.5 0.3]);
xlabel('MET [hr]'); ylabel('C - C_0');
title(sprintf('Jacobi drift over [0,t_{EI}] (max %.2e)', T.CjDrift));

% ---------------- numerical validation ----------------------------------
V.relTol = C.relTol;
V.absTol = C.absTol;
V.CjDrift = T.CjDrift;
V.CjRelDrift = T.CjDrift/abs(T.Cj(1));

% event-detection consistency: evaluate the event functions at the detected
% crossings. Each should be ~0 to solver tolerance.
V.eventResidual = zeros(numel(T.ie),1);
for i = 1:numel(T.ie)
    val = event_functions(T.te(i), T.ye(i,:)', C);
    V.eventResidual(i) = abs(val(T.ie(i)));
end
V.maxEventResidual = max(V.eventResidual);

fprintf('\n--- numerical validation ---\n');
fprintf('  solver                 ode113 (variable-order Adams)\n');
fprintf('  RelTol / AbsTol        %.0e / %.0e\n', V.relTol, V.absTol);
fprintf('  plots/history span     [0, t_EI] only - no atmosphere model past EI\n');
fprintf('  Jacobi drift (abs)     %.3e   over [0, t_EI]\n', V.CjDrift);
fprintf('  Jacobi drift (rel)     %.3e\n', V.CjRelDrift);
fprintf('  max event residual     %.3e\n', V.maxEventResidual);

if doTolStudy
    fprintf('\n  tolerance sensitivity (baseline trajectory):\n');
    fprintf('    %-10s %-14s %-12s %-12s\n','RelTol','t_EI [hr]','gamma [deg]','v_EI [km/s]');
    tols = [1e-9 1e-10 1e-11 1e-12 1e-13];
    V.tolStudy = nan(numel(tols),4);
    Cs = C;
    for i = 1:numel(tols)
        Cs.relTol = tols(i);  Cs.absTol = tols(i);
        s0 = trajectory_solver('tli', deg2rad(C.thetaTLI_deg), C.vTLI_kms/C.VU, Cs);
        Ts = trajectory_solver('propagate', s0, Cs);
        V.tolStudy(i,:) = [tols(i), Ts.tEI*Cs.TU/3600, Ts.gammaEI, Ts.vEI];
        fprintf('    %-10.0e %-14.5f %-12.5f %-12.5f\n', V.tolStudy(i,:));
    end
    fprintf(['    Interpretation: the entry state is extremely sensitive to the\n' ...
             '    trajectory, so agreement across tolerances is evidence the\n' ...
             '    integration - not the physics - has converged.\n']);
end

% ---------------- TLI dispersion sensitivity ----------------------------
% Quantifies the claim (made in the README, next to the corrective-burn
% optimum) that the optimum sits on the corridor boundary with no margin.
% Perturbs only the TLI speed, along the same inertial prograde direction
% used to build the state in trajectory_solver('tli',...); the TLI phase
% angle theta is recovered from the stored s0 = T.Y(1,:) rather than
% assumed, so this works whether or not RUN.retarget was used.
fprintf('\n  TLI speed dispersion sensitivity (baseline trajectory):\n');
fprintf('    %-12s %-14s %-12s\n','dv [m/s]','outcome','gamma [deg]');
s0 = T.Y(1,:)';
theta0 = atan2(s0(2), s0(1) + C.mu);
V.tliSensitivity = [];
for dv_ms = [-2 -1 -0.5 -0.1 0 0.1 0.5 1 2]
    dv_nd = dv_ms/1000/C.VU;
    sp = s0;
    sp(3:4) = sp(3:4) + dv_nd*[-sin(theta0); cos(theta0)];
    Tp = trajectory_solver('propagate', sp, C);
    if isnan(Tp.tPeri)
        fprintf('    %-12.2f %-14s %-12s\n', dv_ms, 'no pericynthion', '-');
        V.tliSensitivity(end+1,:) = [dv_ms, NaN];
    elseif isnan(Tp.tEI)
        fprintf('    %-12.2f %-14s %-12s\n', dv_ms, 'no EI', '-');
        V.tliSensitivity(end+1,:) = [dv_ms, NaN];
    else
        fprintf('    %-12.2f %-14s %-12.3f\n', dv_ms, 'reaches EI', Tp.gammaEI);
        V.tliSensitivity(end+1,:) = [dv_ms, Tp.gammaEI];
    end
end
fprintf(['    Interpretation: this is why the corrective-burn optimum sitting\n' ...
         '    exactly on the corridor boundary (see optimize_corrective_burn.m)\n' ...
         '    is an operational concern, not just a mathematical curiosity - a\n' ...
         '    sub-1-m/s TLI dispersion can move gamma by tens of degrees or\n' ...
         '    remove the free-return entirely.\n']);
end
