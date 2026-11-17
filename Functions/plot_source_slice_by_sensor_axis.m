function plot_source_slice_by_sensor_axis(input_signal, sourcemodel_sel, varargin)
% PLOT_SOURCE_SLICE_BY_SENSOR_AXIS
%
% Plot source values on horizontal XY slices using direct grid mapping.
%
% Inputs:
%   input_signal    : source values OR cell array of axis-specific values
%   sourcemodel_sel : FieldTrip-style sourcemodel structure
%
% Optional:
%   'axesNames'     : names corresponding to cell entries
%                     (default {'R','T1','T2'})
%
%   'selected_axes' : axes to include. If multiple are supplied, values are
%                     averaged across axes.
%
%   'bilateral'     : mirror left hemisphere to right (default true)
%
%   'display_unit'  : colourbar label

fontSizeTitle = 24;
fontSizeAxes  = 24;
fontSizeCB    = 24;

% -------------------------
% Parse inputs
% -------------------------
p = inputParser;

addParameter(p,'axesNames',{'R','T1','T2'});
addParameter(p,'selected_axes',{});
addParameter(p,'bilateral',true);
addParameter(p,'display_unit','');
addParameter(p,'flip_colormap',true);

parse(p,varargin{:});
opt = p.Results;


% -------------------------
% Extract positions
% -------------------------
pos_left = sourcemodel_sel.pos;


% -------------------------
% Process source values
% -------------------------
if iscell(input_signal)

    if isempty(opt.selected_axes)
        selected_axes = opt.axesNames;
    else
        selected_axes = opt.selected_axes;
    end


    axis_idx = find(ismember(opt.axesNames,selected_axes));

    if isempty(axis_idx)
        error('Selected axes not found.');
    end


    vals_all = [];

    for ia = axis_idx(:)'

        vals_axis = input_signal{ia};

        % Ensure sources are rows -> columns
        if isrow(vals_axis)
            vals_axis = vals_axis(:);
        end

        % Average orientations
        if size(vals_axis,2) > 1
            vals_axis = mean(abs(vals_axis),2,'omitnan');
        end

        vals_all = [vals_all vals_axis(:)];

    end


    % Average across selected axes
    vals_left = mean(abs(vals_all),2,'omitnan');


else

    vals_left = input_signal;

    % Average orientations
    if size(vals_left,2) > 1
        vals_left = mean(vals_left,2,'omitnan');
    end

    vals_left = vals_left(:);

end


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

% Global XY limits (same for every subplot)
xlim_global = [min(x) max(x)];
ylim_global = [min(y) max(y)];

% -------------------------
% Colour limits
% -------------------------
climits = [
    min(vals,[],'omitnan')
    max(vals,[],'omitnan')
];


% -------------------------
% Figure
% -------------------------
figure('Color','w');


% -------------------------
% Select slices
% -------------------------
z_levels = unique(z);

pct = 10:10:90;

idx_levels = round((pct/100)*(numel(z_levels)-1))+1;
idx_levels = max(1,min(numel(z_levels),idx_levels));

z_slices = z_levels(idx_levels);

% -------------------------
% Layout
% -------------------------
nSlices = numel(z_slices);

nCols = 3;
nRows = ceil(nSlices/nCols);

t = tiledlayout(nRows,nCols,'TileSpacing','compact','Padding','compact');

% -------------------------
% Plot slices
% -------------------------
for s = 1:nSlices

    z0 = z_slices(s);


    idx = abs(z-z0) < 1e-5;


    pts = [x(idx), y(idx)];
    v   = vals(idx);


    if isempty(v)
        warning('No points near z = %.4f',z0);
        continue
    end

    ax = nexttile;

    scatter(pts(:,1),pts(:,2),100,v,'s','filled');

    axis equal
    xlim(xlim_global)
    ylim(ylim_global)
    axis off

    clim(climits)

    title(sprintf('z = %.0f', z0 * 1000), 'FontSize', fontSizeTitle, 'FontWeight', 'bold')

    set(gca,...
    'Color','w',...
    'Box','off',...
    'Layer','top',...
    'FontSize',fontSizeAxes,...
    'FontName','Arial');
    
end

if opt.flip_colormap
    colormap(flipud(jet))
else
    colormap(jet)
end

% Colorbar
ax_cb = axes('Position',[0 0 1 1],...
             'Visible','off');

if opt.flip_colormap
    colormap(ax_cb, flipud(jet));
else
    colormap(ax_cb, jet);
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