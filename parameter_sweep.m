function S = parameter_sweep(B, C, dvs, alphas, doPlot)
% PARAMETER_SWEEP  Systematic study of the corrective burn design space.
%
% Requires C.gammaTarget_deg to already be set to the CURRENT baseline's
% emergent gamma_EI (main_apollo13.m does this at runtime right after
% solving the baseline; constants.m deliberately does not hard-code it -
% see constants.m).
%
% Sweeps burn magnitude and direction, recording for each case:
%   entry interface epoch, return-time saving, entry flight path angle,
%   entry speed, and whether the trajectory reaches the entry interface at all.
%
% IMPORTANT RESULT (reproduced by the default grid):
% a grid of this resolution finds essentially NO cases inside the entry
% corridor. That is not a bug. The corridor constraint gamma = gamma_target
% defines a thin curve in the (dv, alpha) plane, and any practical grid steps
% across it. This is the quantitative justification for using a root finder /
% optimiser rather than brute force - see optimize_corrective_burn.m.
%
% Complexity: numel(dvs)*numel(alphas) integrations. The default grid is
% ~800 cases; expect a few minutes.

if nargin < 3 || isempty(dvs),    dvs    = 0:20:420;  end
if nargin < 4 || isempty(alphas), alphas = 0:10:350;  end
if nargin < 5, doPlot = true; end

nD = numel(dvs);  nA = numel(alphas);
S.dvs = dvs;  S.alphas = alphas;
S.gamma  = nan(nD, nA);
S.saving = nan(nD, nA);
S.vEI    = nan(nD, nA);
S.reach  = false(nD, nA);

fprintf('   sweeping %d x %d = %d cases\n', nD, nA, nD*nA);
for i = 1:nD
    for j = 1:nA
        r = burn_model(dvs(i), alphas(j), B, C);
        S.reach(i,j) = r.reachesEI;
        if r.reachesEI
            S.gamma(i,j)  = r.gamma;
            S.saving(i,j) = r.saving_hr;
            S.vEI(i,j)    = r.vEI;
        end
    end
    fprintf('     dv = %5.0f m/s done\n', dvs(i));
end

% Feasibility: inside the corridor AND actually shortening the return.
% Both thresholds come from constants.m and are stated there.
S.feasible = abs(S.gamma - C.gammaTarget_deg) <= C.gammaTol_deg & ...
             S.saving > 0;
S.nFeasible = sum(S.feasible(:));

fprintf('   cases reaching EI      : %d / %d\n', sum(S.reach(:)), nD*nA);
fprintf('   cases inside corridor  : %d / %d\n', S.nFeasible, nD*nA);
if S.nFeasible == 0
    fprintf(['   -> grid resolution cannot resolve the corridor. This is the\n' ...
             '      expected outcome and motivates the optimiser.\n']);
end

if doPlot
    figure('Name','Corrective burn design space','Color','w', ...
           'Position',[120 120 1080 420]);

    subplot(1,2,1);
    imagesc(alphas, dvs, S.gamma); set(gca,'YDir','normal');
    caxis([-90 0]); colorbar; colormap(gca, parula);
    xlabel('burn direction \alpha [deg]'); ylabel('\Deltav [m/s]');
    title('Entry flight path angle \gamma_{EI} [deg]');

    subplot(1,2,2);
    imagesc(alphas, dvs, S.saving); set(gca,'YDir','normal');
    colorbar; xlabel('burn direction \alpha [deg]'); ylabel('\Deltav [m/s]');
    title('Return time saving [hr]  (negative = delayed)');
end
end
