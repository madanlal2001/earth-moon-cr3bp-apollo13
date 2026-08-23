function mission_animation(T, C, A)
% MISSION_ANIMATION  Presentation-mode animation of the mission.
%
% -------------------------------------------------------------------------
% COORDINATE FRAME
%
% The dynamics are integrated in the rotating barycentric frame. For an
% intuitive "leaving Earth / arriving at the Moon" view the animation uses an
% EARTH-CENTRED INERTIAL frame, derived exactly from the integrated state -
% nothing is redrawn by hand.
%
% Let rho be the Earth-relative rotating position:
%       rho = [x + mu; y]
% Earth is fixed at (-mu,0) in the rotating frame, so rho is exactly the
% Earth-to-spacecraft vector. Rotating to inertial axes through the frame
% angle (which equals nondimensional time, since the mean motion is 1):
%
%       R(t)   = [cos t, -sin t; sin t, cos t]
%       r_ECI  = R(t) * rho
%       v_ECI  = R(t) * ( v_rot + omega x rho ),   omega x rho = [-rho_y; rho_x]
%
% The Moon sits at (1-mu,0) in the rotating frame, so its Earth-relative
% position is exactly [1;0] and in this frame it traces the unit circle:
%       r_moon_ECI = R(t) * [1; 0]
%
% This is a rigid rotation of the integrated solution. No dynamics are
% changed for the sake of the picture.
% -------------------------------------------------------------------------
% CAMERA
%
% A single fixed axis cannot show both a 6378 km Earth and a 384400 km
% transfer. The camera is therefore a keyframed (focus, half-width) pair:
%
%   focus w    0 = Earth-centred, 1 = Moon-centred; centre = w * r_moon_ECI
%   half-width H   axis half-span in LU
%
% Keyframes are placed at fractions of the ACTUAL event times (pericynthion,
% entry interface) from the solved trajectory, so the camera stays in step
% with the physics if the targets change.
%
% Interpolation: smoothstep in time; half-width interpolated GEOMETRICALLY
% (linear in log H) because the zoom range spans a factor of ~35 and linear
% interpolation would look like an abrupt lurch at the wide end.
% -------------------------------------------------------------------------

if nargin < 3, A = struct; end
A = default_anim_config(A);

% ---------- resample the solved trajectory on a uniform time grid --------
% Solved ONCE here; the animation loop only updates graphics handles.
tg = linspace(0, T.tEI, A.nFrames);
opts = odeset('RelTol', C.relTol, 'AbsTol', C.absTol);
[~, Y] = ode113(@(t,s) cr3bp_dynamics(t,s,C), tg, T.Y(1,:)', opts);

% ---------- transform to Earth-centred inertial --------------------------
n   = numel(tg);
rho = [Y(:,1) + C.mu, Y(:,2)];
ct  = cos(tg(:));  st = sin(tg(:));
Xe  =  rho(:,1).*ct - rho(:,2).*st;
Ye  =  rho(:,1).*st + rho(:,2).*ct;

vrx = Y(:,3) - rho(:,2);          % v_rot + omega x rho
vry = Y(:,4) + rho(:,1);
VX  = vrx.*ct - vry.*st;
VY  = vrx.*st + vry.*ct;

Xm = ct;  Ym = st;                                  % Moon in ECI
rE = hypot(Xe, Ye)*C.LU;                            % Earth range [km]
rM = hypot(Xe - Xm, Ye - Ym)*C.LU;                  % Moon range  [km]
vI = hypot(VX, VY)*C.VU;                            % inertial speed [km/s]

iPeri = find(tg >= T.tPeri, 1, 'first');
if isempty(iPeri), iPeri = n; end

% ---------- camera keyframes --------------------------------------------
tp = T.tPeri;  tE = T.tEI;
KF = [ 0.00*tp,            0.0,  0.045
       0.10*tp,            0.0,  0.30
       0.55*tp,            0.5,  1.25
       0.92*tp,            1.0,  0.09
       1.00*tp,            1.0,  0.028
       1.08*tp,            1.0,  0.09
       tp + 0.45*(tE-tp),  0.5,  1.25
       tp + 0.88*(tE-tp),  0.0,  0.30
       tE,                 0.0,  0.040 ];

% ---------- figure -------------------------------------------------------
BG   = [0.03 0.04 0.07];
FG   = [0.91 0.93 0.97];
MUT  = [0.48 0.53 0.62];
BLUE = [0.30 0.62 0.88];
AMB  = [0.90 0.72 0.22];
GREY = [0.55 0.57 0.62];

fig = figure('Name','Apollo 13 abort - mission animation','Color',BG, ...
             'Position',[60 60 A.width A.height],'InvertHardcopy','off');
ax = axes('Parent',fig,'Position',[0.06 0.09 0.88 0.80],'Color',BG, ...
          'XColor',MUT,'YColor',MUT,'GridColor',[0.18 0.22 0.30], ...
          'GridAlpha',0.5,'Box','on');
hold(ax,'on');  grid(ax,'on');  daspect(ax,[1 1 1]);
xlabel(ax,'Earth-centred inertial X  [LU]','FontSize',8,'Color',MUT);
ylabel(ax,'Y  [LU]','FontSize',8,'Color',MUT);

% Moon orbit reference
th = linspace(0,2*pi,400);
plot(ax, cos(th), sin(th), ':', 'Color',[0.20 0.26 0.36],'LineWidth',0.8);

% bodies drawn to TRUE physical scale
hEarth = fill(ax, NaN, NaN, BLUE, 'EdgeColor',[0.55 0.75 0.95],'LineWidth',0.7);
hMoon  = fill(ax, NaN, NaN, GREY, 'EdgeColor',[0.75 0.77 0.82],'LineWidth',0.7);
hSOI   = plot(ax, NaN, NaN, '--','Color',[0.35 0.45 0.60],'LineWidth',0.7);
hEIc   = plot(ax, NaN, NaN, '-','Color',[0.60 0.35 0.35],'LineWidth',0.7);

hOut   = plot(ax, NaN, NaN, '-','Color',BLUE,'LineWidth',1.8);   % outbound
hRet   = plot(ax, NaN, NaN, '-','Color',AMB ,'LineWidth',1.8);   % return
hPeriM = plot(ax, NaN, NaN, 'o','MarkerSize',5,'MarkerEdgeColor',AMB, ...
              'MarkerFaceColor','none','LineWidth',1.2);
hSC    = spacecraft_graphics(ax,'create');

tEarth = text(ax, NaN, NaN, 'EARTH','Color',BLUE,'FontSize',8, ...
              'FontWeight','bold','HorizontalAlignment','center');
tMoon  = text(ax, NaN, NaN, 'MOON','Color',GREY,'FontSize',8, ...
              'FontWeight','bold','HorizontalAlignment','center');

% ---------- static furniture --------------------------------------------
annotation(fig,'textbox',[0.06 0.925 0.6 0.06],'String', ...
    'CIRCUMLUNAR FREE-RETURN / ABORT TRAJECTORY', ...
    'Color',FG,'FontSize',14,'FontWeight','bold','EdgeColor','none', ...
    'VerticalAlignment','middle');
annotation(fig,'textbox',[0.06 0.895 0.86 0.04],'String', ...
    'Planar Earth-Moon CR3BP  |  Earth-centred inertial view  |  spacecraft marker is a symbol, not to scale', ...
    'Color',MUT,'FontSize',8,'EdgeColor','none','VerticalAlignment','middle');

% phase timeline
phases = {'TLI','TRANSLUNAR COAST','LUNAR FLYBY','TRANSEARTH COAST','ENTRY'};
hPh = gobjects(1,numel(phases));
x0 = 0.06;
for k = 1:numel(phases)
    hPh(k) = annotation(fig,'textbox',[x0 0.855 0.19 0.035], ...
        'String',phases{k},'Color',MUT,'FontSize',8,'EdgeColor','none', ...
        'VerticalAlignment','middle','FontName','Consolas');
    x0 = x0 + 0.175;
end

hHUD = annotation(fig,'textbox',[0.062 0.115 0.24 0.20],'String','', ...
    'Color',FG,'FontSize',9,'FontName','Consolas','EdgeColor',[0.20 0.24 0.32], ...
    'BackgroundColor',[0.06 0.08 0.12],'VerticalAlignment','top','Margin',6);

hEvent = annotation(fig,'textbox',[0.60 0.115 0.33 0.075],'String','', ...
    'Color',AMB,'FontSize',10,'FontName','Consolas','EdgeColor','none', ...
    'HorizontalAlignment','right','VerticalAlignment','top');

% ---------- export setup -------------------------------------------------
vw = [];
if A.save
    switch lower(A.format)
        case 'mp4'
            % MPEG-4 profile is unavailable on some Linux installations.
            % Fall back to Motion JPEG AVI rather than failing outright.
            try
                vw = VideoWriter(A.filename,'MPEG-4');
            catch
                warning('mission_animation:mp4','MPEG-4 unavailable, using Motion JPEG AVI');
                vw = VideoWriter([A.filename '.avi'],'Motion JPEG AVI');
            end
            vw.FrameRate = A.fps;  open(vw);
        case 'gif'
            % handled inline below
        otherwise
            error('unknown export format %s', A.format);
    end
end

% ---------- animation loop ----------------------------------------------
circT = linspace(0,2*pi,120);
for i = 1:n
    [cx, cy, H] = camera_state(tg(i), KF, Xm(i), Ym(i));

    set(ax,'XLim',[cx-H cx+H],'YLim',[cy-H cy+H]);

    % bodies at true scale
    set(hEarth,'XData',(C.rImp)*cos(circT),'YData',(C.rImp)*sin(circT));
    set(hMoon, 'XData',Xm(i)+C.rMoon*cos(circT), ...
               'YData',Ym(i)+C.rMoon*sin(circT));

    % SOI and EI circles only when the relevant body fills enough of frame
    if H < 0.35
        set(hSOI,'XData',Xm(i)+(C.rSOI/C.LU)*cos(circT), ...
                 'YData',Ym(i)+(C.rSOI/C.LU)*sin(circT));
    else
        set(hSOI,'XData',NaN,'YData',NaN);
    end
    if H < 0.12
        set(hEIc,'XData',C.rEI*cos(circT),'YData',C.rEI*sin(circT));
    else
        set(hEIc,'XData',NaN,'YData',NaN);
    end

    % trails, outbound and return distinguished
    if A.trail, j0 = 1; else, j0 = max(1, i - A.trailLength); end
    k = min(i, iPeri);
    set(hOut,'XData',Xe(j0:k),'YData',Ye(j0:k));
    if i > iPeri
        set(hRet,'XData',Xe(iPeri:i),'YData',Ye(iPeri:i));
        set(hPeriM,'XData',Xe(iPeri),'YData',Ye(iPeri));
    end

    % spacecraft, sized as a constant fraction of the current view
    vh = [VX(i); VY(i)] / hypot(VX(i), VY(i));
    spacecraft_graphics(ax,'update',hSC,[Xe(i) Ye(i)],vh, A.scMarker*H);

    set(tEarth,'Position',[0, -C.rImp - 0.10*H]);
    set(tMoon, 'Position',[Xm(i), Ym(i) + C.rMoon + 0.08*H]);

    % phase highlight
    ip = phase_index(tg(i), T, rM(i), C);
    for kk = 1:numel(hPh)
        if kk == ip
            set(hPh(kk),'Color',AMB,'FontWeight','bold');
        else
            set(hPh(kk),'Color',MUT,'FontWeight','normal');
        end
    end

    % HUD
    hud = sprintf([ ...
        'MET        %7.2f hr\n' ...
        '           %7.2f d\n' ...
        'PHASE      %s\n' ...
        'EARTH RNG  %9.0f km\n' ...
        'MOON RNG   %9.0f km\n' ...
        'LUNAR ALT  %9.0f km\n' ...
        'SPEED      %7.3f km/s'], ...
        tg(i)*C.TU/3600, tg(i)*C.TU/86400, phases{ip}, ...
        rE(i), rM(i), rM(i)-C.RM, vI(i));
    if rE(i) < 1.5e5
        s_now = [Xe(i);Ye(i);VX(i);VY(i)];
        g_now = asind( ([Xe(i);Ye(i)]'*[VX(i);VY(i)]) / ...
                       (hypot(Xe(i),Ye(i))*hypot(VX(i),VY(i))) );
        hud = [hud sprintf('\nFPA        %7.3f deg', g_now)]; %#ok<AGROW>
    end
    set(hHUD,'String',hud);

    % event callouts, using COMPUTED values only
    if abs(i - iPeri) <= 2
        set(hEvent,'String',sprintf('LUNAR FLYBY / PERICYNTHION\naltitude %.1f km', T.hPeri));
    elseif i == n
        set(hEvent,'String',sprintf(['ENTRY INTERFACE (%.0f km)\n' ...
            'v = %.4f km/s   gamma = %.3f deg'], C.hEI, T.vEI, T.gammaEI));
    elseif i > iPeri + 2 && i < n - 3
        set(hEvent,'String','');
    end

    drawnow limitrate
    if A.pause > 0, pause(A.pause); end

    if A.save
        fr = getframe(fig);
        if strcmpi(A.format,'mp4')
            writeVideo(vw, fr);
        else
            [ind,cm] = rgb2ind(frame2im(fr),256);
            if i == 1
                imwrite(ind,cm,[A.filename '.gif'],'gif','LoopCount',inf,'DelayTime',1/A.fps);
            elseif mod(i, A.gifSkip) == 0
                imwrite(ind,cm,[A.filename '.gif'],'gif','WriteMode','append','DelayTime',1/A.fps);
            end
        end
    end
end

if ~isempty(vw), close(vw); end
end

% =========================================================================
function [cx, cy, H] = camera_state(t, KF, xm, ym)
% Interpolate the keyframe table at time t.
% Focus weight blends the centre between Earth (origin) and the Moon.
% Half-width is interpolated in log space (see header).
if t <= KF(1,1)
    w = KF(1,2);  H = KF(1,3);
elseif t >= KF(end,1)
    w = KF(end,2);  H = KF(end,3);
else
    k = find(KF(:,1) <= t, 1, 'last');
    u = (t - KF(k,1)) / (KF(k+1,1) - KF(k,1));
    s = 3*u^2 - 2*u^3;                       % smoothstep
    w = (1-s)*KF(k,2) + s*KF(k+1,2);
    H = exp( (1-s)*log(KF(k,3)) + s*log(KF(k+1,3)) );
end
cx = w*xm;  cy = w*ym;
end

% =========================================================================
function ip = phase_index(t, T, rM_km, C)
if t < 0.02*T.tPeri
    ip = 1;                                  % TLI
elseif rM_km < C.rSOI
    ip = 3;                                  % lunar flyby
elseif t < T.tPeri
    ip = 2;                                  % translunar coast
elseif t > 0.97*T.tEI
    ip = 5;                                  % entry
else
    ip = 4;                                  % transearth coast
end
end

% =========================================================================
function A = default_anim_config(A)
d = struct('nFrames',700,'pause',0.001,'trail',true,'trailLength',120, ...
           'save',false,'format','mp4','filename','apollo13_mission', ...
           'fps',25,'gifSkip',3,'width',1180,'height',760,'scMarker',0.022);
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(A,f{i}), A.(f{i}) = d.(f{i}); end
end
end
