function h = spacecraft_graphics(ax, action, h, pos, vhat, scale)
% SPACECRAFT_GRAPHICS  Simple schematic CSM marker.
%
% h = spacecraft_graphics(ax,'create')
%     spacecraft_graphics(ax,'update',h,pos,vhat,scale)
%
% The marker is a stylised command/service module: conical CM, cylindrical
% SM body, engine bell, and a high-gain antenna stub. It is drawn aligned
% with the velocity direction so the viewer can see the vehicle turn through
% the swingby.
%
% SCALE NOTE: the marker size is set in AXES-FRACTION terms and rescaled
% every frame, so it stays legible at every zoom level. It is therefore a
% SYMBOL, NOT PHYSICAL SCALE. At the zoom levels used here the real vehicle
% would be far smaller than one screen pixel. The animation labels this
% explicitly so the figure cannot be read as a scale drawing.
%
% Body geometry is defined in a local frame with +x along the velocity
% vector, then rotated and translated each frame.

switch lower(action)
    case 'create'
        h.body = patch(ax, 'XData',NaN,'YData',NaN, ...
            'FaceColor',[0.82 0.84 0.88],'EdgeColor',[0.25 0.28 0.34], ...
            'LineWidth',0.6,'Clipping','on');
        h.cone = patch(ax, 'XData',NaN,'YData',NaN, ...
            'FaceColor',[0.93 0.94 0.96],'EdgeColor',[0.25 0.28 0.34], ...
            'LineWidth',0.6,'Clipping','on');
        h.bell = patch(ax, 'XData',NaN,'YData',NaN, ...
            'FaceColor',[0.45 0.48 0.55],'EdgeColor','none','Clipping','on');
        h.ant  = line(ax, NaN, NaN, 'Color',[0.75 0.78 0.84], ...
            'LineWidth',0.9,'Clipping','on');

    case 'update'
        % local geometry, +x = velocity direction
        cone = [ 1.0 0; 0.35  0.30; 0.35 -0.30 ];
        body = [ 0.35 0.32; -0.55 0.32; -0.55 -0.32; 0.35 -0.32 ];
        bell = [-0.55 0.22; -0.95 0.34; -0.95 -0.34; -0.55 -0.22 ];
        ant  = [ 0.05 0.32; 0.05 0.72 ];

        Rm = [vhat(1) -vhat(2); vhat(2) vhat(1)];   % rotate +x onto vhat

        set(h.cone, 'XData', pos(1) + scale*(Rm(1,:)*cone')', ...
                    'YData', pos(2) + scale*(Rm(2,:)*cone')');
        set(h.body, 'XData', pos(1) + scale*(Rm(1,:)*body')', ...
                    'YData', pos(2) + scale*(Rm(2,:)*body')');
        set(h.bell, 'XData', pos(1) + scale*(Rm(1,:)*bell')', ...
                    'YData', pos(2) + scale*(Rm(2,:)*bell')');
        set(h.ant,  'XData', pos(1) + scale*(Rm(1,:)*ant')', ...
                    'YData', pos(2) + scale*(Rm(2,:)*ant')');
    otherwise
        error('unknown action %s', action);
end
end
