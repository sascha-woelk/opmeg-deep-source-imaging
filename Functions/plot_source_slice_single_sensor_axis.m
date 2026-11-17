function plot_source_slice_single_sensor_axis(input_signal, source_pos, varargin)
% PLOT_SOURCE_SLICE_BY_SENSOR_AXIS
%
% Plot source values on horizontal XY slices using direct grid mapping.
%
% Inputs:
%   input_signal    : source values OR cell array of axis-specific values
%   source_pos      : source coordinates
%
% Optional:
%
%   'bilateral'     : mirror left hemisphere to right (default true)
%
%   'display_unit'  : colourbar label

fontSizeTitle = 20;
fontSizeAxes  = 20;
fontSizeCB    = 20;

% -------------------------
% Parse inputs
% -------------------------
p = inputParser;

addParameter(p,'bilateral',true);
addParameter(p,'display_unit','');
addParameter(p,'flip_colormap',true);
addParameter(p,'clim_low',[]);
addParameter(p,'clim_high',[]);
addParameter(p,'outline',[]);
addParameter(p,'colorbar',[]);
addParameter(p,'selected_axes',{'x','y','z'});
addParameter(p,'n_slices',3);

parse(p,varargin{:});
opt = p.Results;

% -------------------------
% Extract selected axes
% -------------------------
axis_names  = {'x','y','z'};
axis_titles = {'Sagittal','Coronal','Axial'};

selected_axes = lower(string(opt.selected_axes));

[~, axis_idx] = ismember(selected_axes, axis_names);

if any(axis_idx == 0)
    error('selected_axes must contain only x, y, or z.');
end

% -------------------------
% Extract positions
% -------------------------
pos_left = source_pos;

% -------------------------
% Process source values
% -------------------------
vals_left = input_signal;
vals_left = vals_left(:);

% -------------------------
% Bilateral symmetry
% -------------------------
if opt.bilateral

    pos_right = pos_left;
    pos_right(:,1) = -pos_left(:,1);

    pos = [pos_left; pos_right];
    vals = [vals_left; vals_left];

else

    pos = pos_left;
    vals = vals_left;

end


% -------------------------
% Coordinates
% -------------------------
x = round(pos(:,1),4);
y = round(pos(:,2),4);
z = round(pos(:,3),4);

% -------------------------
% Global plot limits
% -------------------------

% % Global XY limits (same for every subplot)
global_limits = {
    [min(y) max(y)], [min(z) max(z)]   % X slice
    [min(x) max(x)], [min(z) max(z)]   % Y slice
    [min(x) max(x)], [min(y) max(y)]   % Z slice
};

% -------------------------
% Colour limits
% -------------------------
if ~isempty(opt.clim_low) & ~isempty(opt.clim_high)
    climits = [
        opt.clim_low
        opt.clim_high
    ];
elseif ~isempty(opt.clim_low)
    climits = [
        opt.clim_low
        max(vals,[],'omitnan')
    ];

else
    climits = [
        min(vals,[],'omitnan')
        max(vals,[],'omitnan')
    ];
end

% -------------------------
% Select slices dynamically
% -------------------------

pct = linspace(28, 72, opt.n_slices);

coords = {x, y, z};

slice_levels = cell(3,1);

for ax = axis_idx

    levels = unique(coords{ax});

    % Physical coordinate corresponding to each percentage
    target_levels = min(levels) + ...
        (pct/100) .* (max(levels) - min(levels));

    % Find nearest actual grid coordinate
    idx_levels = zeros(size(target_levels));

    for i = 1:numel(target_levels)

        [~, idx_levels(i)] = ...
            min(abs(levels - target_levels(i)));

    end

    slice_levels{ax} = levels(idx_levels);

end

% -------------------------
% Figure / layout
% -------------------------
figure('Color','w');

t = tiledlayout(numel(axis_idx), opt.n_slices,...
    'TileSpacing','compact',...
    'Padding','compact');


% -------------------------
% Plot slices
% -------------------------

for ia = 1:numel(axis_idx)

    ax = axis_idx(ia);

    for s = 1:opt.n_slices

        level = slice_levels{ax}(s);

        % -------------------------------------------------
        % Select points on this slice
        % -------------------------------------------------
        coord = coords{ax};

        idx = abs(coord - level) < 1e-5;

        if ~any(idx)
            warning('No points near %s = %.4f',...
                axis_names{ax},level);
            continue
        end

        % -------------------------------------------------
        % Determine the two plotting dimensions
        % -------------------------------------------------
        other_axes = setdiff(1:3,ax);

        plot_coord_1 = coords{other_axes(1)};
        plot_coord_2 = coords{other_axes(2)};

        pts = [ ...
            plot_coord_1(idx), ...
            plot_coord_2(idx) ...
        ];

        v = vals(idx);

        % -------------------------------------------------
        % Plot
        % -------------------------------------------------
        ax_plot = nexttile;

        hold(ax_plot,'on');

        scatter(ax_plot,...
            pts(:,1),...
            pts(:,2),...
            50,...
            v,...
            'o',...
            'filled');

        axis(ax_plot,'equal');
        axis(ax_plot,'off');

        clim(ax_plot,climits);

        % -------------------------------------------------
        % Title
        % -------------------------------------------------
        title(ax_plot,...
            sprintf('%s = %.1f', ...
            axis_names{ax},...
            level * 1000),...
            'FontSize',fontSizeTitle,...
            'FontWeight','bold');

        set(ax_plot,...
            'Color','w',...
            'Box','off',...
            'Layer','top',...
            'FontSize',fontSizeAxes,...
            'FontName','Arial');

        xlim(ax_plot,global_limits{ax,1});
        ylim(ax_plot,global_limits{ax,2});

    end
end

% -------------------------
% Add one vertical label per row
% -------------------------
% for ia = 1:numel(axis_idx)
% 
%     ax = axis_idx(ia);
% 
%     % Get first tile in this row
%     ax_row = nexttile((ia-1)*opt.n_slices + 1);
% 
%     text(ax_row,...
%         -0.15, 0.5,...
%         axis_titles{ax},...
%         'Units','normalized',...
%         'Rotation',90,...
%         'HorizontalAlignment','center',...
%         'VerticalAlignment','middle',...
%         'FontSize',fontSizeTitle,...
%         'FontWeight','bold',...
%         'FontName','Arial',...
%         'Clipping','off');
% 
% end

if opt.flip_colormap
    colormap(flipud(inferno))
else
    colormap(inferno)
end

% Colorbar
if opt.colorbar
    ax_cb = axes('Position',[0 0 1 1],...
                 'Visible','off');
    % Flip colormap
    if opt.flip_colormap
        colormap(ax_cb, flipud(inferno));
    else
        colormap(ax_cb, inferno);
    end
    
    clim(ax_cb, climits);
    
    cb = colorbar(ax_cb);
    cb.Position = [0.94 0.2 0.01 0.6];
    cb.FontSize = fontSizeCB;
    cb.FontName = 'Arial';
    
    if ~isempty(opt.display_unit)
        cb.Label.String = opt.display_unit;
        cb.Label.FontSize = fontSizeCB + 2;
        cb.Label.FontWeight = 'bold';
    end
end

end