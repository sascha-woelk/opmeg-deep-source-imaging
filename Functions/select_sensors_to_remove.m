function [grad_subset, kept_idx, removed_idx] = select_sensors_to_remove(grad, projection)
% Interactively select sensors to remove by drawing a polygon on a 2D projection.
%
% Draw a closed polygon around the sensors you want to remove, then
% double-click (or right-click → Close) to confirm. The function returns
% a grad structure with those sensors stripped out.
%
% Inputs:
%   grad        – FieldTrip grad structure (metres)
%   projection  – '2d_front'  XZ plane, view from front       [default]
%                 '2d_top'    XY plane, view from above
%                 '2d_side'   YZ plane, view from right
%                 'flat'      azimuthal equidistant (topomap-style, top-down)
%
% Outputs:
%   grad_subset  – grad with selected sensors removed
%   kept_idx     – indices into grad of retained sensors
%   removed_idx  – indices into grad of removed sensors

if nargin < 2, projection = '2d_front'; end

pos3d = grad.chanpos;
[pos2d, ax_labels] = project_to_2d(pos3d, projection);

%% Plot sensors in 2D
fig = figure('Name', 'Select sensors to remove', 'NumberTitle', 'off');
ax  = axes(fig);
hold(ax, 'on'); axis(ax, 'equal'); grid(ax, 'on');

scatter(ax, pos2d(:,1), pos2d(:,2), 60, [0.2 0.5 0.8], 'filled');
for i = 1:size(pos2d, 1)
    text(ax, pos2d(i,1), pos2d(i,2), sprintf('  %d', i), ...
        'FontSize', 7, 'Color', 'k');
end

xlabel(ax, ax_labels{1});
ylabel(ax, ax_labels{2});
title(ax, sprintf(['Draw a polygon around the sensors to REMOVE  (%s view)\n' ...
                   'Double-click or right-click to close the polygon'], projection));

%% Draw polygon — use drawpolygon if available, otherwise ginput
if exist('drawpolygon', 'file')
    roi      = drawpolygon(ax);
    waitfor(roi, 'Selected', true);   % wait for double-click confirmation
    vertices = roi.Position;
else
    % Fallback: click vertices manually, press Enter to close
    disp('Click to place polygon vertices. Press Enter when done.');
    [vx, vy] = ginput();
    vertices = [vx, vy];
    % Close the polygon visually
    plot(ax, [vertices(:,1); vertices(1,1)], [vertices(:,2); vertices(1,2)], ...
        'r-', 'LineWidth', 1.5);
end

%% Classify sensors
in_poly     = inpolygon(pos2d(:,1), pos2d(:,2), vertices(:,1), vertices(:,2));
removed_idx = find( in_poly);
kept_idx    = find(~in_poly);

% Highlight the selection
scatter(ax, pos2d(removed_idx,1), pos2d(removed_idx,2), 100, 'r', 'filled');
scatter(ax, pos2d(kept_idx,1),    pos2d(kept_idx,2),     60, [0.2 0.5 0.8], 'filled');
legend(ax, {'kept', 'removed'}, 'Location', 'best');
title(ax, sprintf('%d sensors removed, %d remaining — close figure to continue', ...
    numel(removed_idx), numel(kept_idx)));

waitfor(fig);   % pause until the user closes the figure

%% Build filtered grad
grad_subset          = grad;
grad_subset.label    = grad.label(kept_idx);
grad_subset.chanpos  = grad.chanpos(kept_idx, :);
grad_subset.chanori  = grad.chanori(kept_idx, :);
grad_subset.chanunit = grad.chanunit(kept_idx);
grad_subset.chantype = grad.chantype(kept_idx);
grad_subset.coilpos  = grad.coilpos(kept_idx, :);
grad_subset.coilori  = grad.coilori(kept_idx, :);
grad_subset.tra      = grad.tra(kept_idx, kept_idx);

fprintf('Removed %d sensors, %d remaining.\n', numel(removed_idx), numel(kept_idx));
end

% ---------------------------------------------------------------------------
function [pos2d, ax_labels] = project_to_2d(pos3d, projection)

switch lower(projection)
    case '2d_front'                     % XZ — view from front (Y axis)
        pos2d     = pos3d(:, [1 3]);
        ax_labels = {'X (left–right, m)', 'Z (inferior–superior, m)'};

    case '2d_top'                       % XY — view from above (Z axis)
        pos2d     = pos3d(:, [1 2]);
        ax_labels = {'X (left–right, m)', 'Y (posterior–anterior, m)'};

    case '2d_side'                      % YZ — view from right (X axis)
        pos2d     = pos3d(:, [2 3]);
        ax_labels = {'Y (posterior–anterior, m)', 'Z (inferior–superior, m)'};

    case 'flat'                         % azimuthal equidistant (topomap)
        % Normalise to unit sphere then project from the top
        p    = pos3d ./ vecnorm(pos3d, 2, 2);
        % Colatitude (angle from +Z), azimuth
        col  = acos(p(:,3));            % 0 at top, pi at bottom
        az   = atan2(p(:,1), p(:,2));   % standard azimuth
        pos2d = [col .* sin(az), col .* cos(az)];
        ax_labels = {'', ''};

    otherwise
        error('Unknown projection "%s". Use ''2d_front'', ''2d_top'', ''2d_side'', or ''flat''.', projection);
end
end
