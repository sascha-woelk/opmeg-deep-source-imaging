function plot_snr_delta_on_surface(snr_delta, source_location, surface_mesh, varargin)
% PLOT_SNR_DELTA_ON_SURFACE
% Plot SNR difference (or any scalar source metric) on a cortical surface,
% using the same formatting and options as plot_forward_model_metric2.
%
% Required inputs:
%   snr_delta       - [nSources x 1] vector
%   source_location - [nSources x 3] positions (metres or mm; must match surface_mesh.unit)
%   surface_mesh    - struct with .pos [Nv x 3], .tri [Nf x 3], .unit
%
% Optional name/value pairs (matching plot_forward_model_metric2 style):
%   'plot_type'     - 'surface' or 'pointcloud'          (default: 'surface')
%   'title'         - figure title string                (default: '')
%   'clim_low'      - lower colour limit                 (default: auto)
%   'clim_high'     - upper colour limit                 (default: auto)
%   'mask_above'    - values above become NaN            (default: +Inf)
%   'mask_below'    - values below become NaN            (default: -Inf)
%   'surface_type'  - 'cortex' or 'subcortex'            (default: 'cortex')
%   'flip_colormap' - true/false                         (default: true)
%   'grad'          - sensor struct for context (optional)
%   'source_mask'   - logical source mask [nSources x 1]
%   'display_mesh'  - mesh used for visualization
%   'display_unit'  - colourbar label
%   'extend_plot'   - true/false (add to existing figure)(default: false)
%   'context_mesh'  - optional mesh for pointcloud context
%
% Notes:
%   - source_mask is applied BEFORE interpolation.
%   - masked sources become NaN and do not influence smoothing.
%   - Units of source_location must match surface_mesh.pos.

fontSizeTitle = 24;
fontSizeAxes  = 24;
fontSizeCB    = 24;

%% =========================================================
%% INPUT PARSING
%% =========================================================
p = inputParser;

addParameter(p, 'plot_type',     'surface');
addParameter(p, 'title',         '');
addParameter(p,'clim_low',[]);
addParameter(p,'clim_high',[]);
addParameter(p, 'mask_above',    +Inf);
addParameter(p, 'mask_below',    -Inf);
addParameter(p, 'surface_type',  'cortex');
addParameter(p, 'flip_colormap', true);
addParameter(p, 'grad',          []);
addParameter(p, 'source_mask',   []);
addParameter(p, 'display_mesh',  []);
addParameter(p, 'display_unit',  '');
addParameter(p, 'extend_plot',   false);
addParameter(p, 'context_mesh',  []);

parse(p, varargin{:});
opt = p.Results;

left_only = strcmp(opt.surface_type, 'subcortex');

%% =========================================================
%% APPLY THRESHOLD MASK
%% =========================================================
vals = snr_delta(:);

vals(vals > opt.mask_above) = NaN;
vals(vals < opt.mask_below) = NaN;

%% =========================================================
%% APPLY SOURCE MASK
%% =========================================================
if ~isempty(opt.source_mask)

    mask = logical(opt.source_mask(:));

    assert(numel(mask) == numel(vals), ...
        'source_mask must match number of sources');

    vals(~mask) = NaN;

end

%% =========================================================
%% COLORMAP
%% =========================================================
if opt.flip_colormap
    cmap = flipud(inferno(256));  % matches your style (you can swap for brewermap)
else
    cmap = inferno(256);
end

%% =========================================================
%% COLOR LIMITS
%% =========================================================
if ~isempty(opt.clim_low) & ~isempty(opt.clim_high)
    climits = [opt.clim_low; opt.clim_high];

elseif ~isempty(opt.clim_low)
    climits = [opt.clim_low; max(vals,[],'omitnan')];

else
    valid_vals = vals(~isnan(vals));

    if isempty(valid_vals)
        climits = [0; 1];
    else
        climits = [min(valid_vals); max(valid_vals)];
    end
end

%% =========================================================
%% PREPARE SOURCE POSITIONS
%% =========================================================
src_pos = double(source_location);  % [nSources x 3]

% If you want left-hemisphere only for subcortex:
if left_only
    keep = src_pos(:,1) < 0;
    if ~isempty(opt.source_mask)
        keep = keep & logical(opt.source_mask(:));
    end

    src_pos = src_pos(keep, :);
    vals    = vals(keep);
end

%% =========================================================
%% POINT CLOUD PLOT
%% =========================================================
if strcmp(opt.plot_type, 'pointcloud')

    if left_only
        keep = src_pos(:,1) < 0;
        if ~isempty(opt.source_mask)
            keep = keep & logical(opt.source_mask(:));
        end

        src_pos_plot = src_pos(keep, :);
        vals_plot    = vals(keep);
    else
        src_pos_plot = src_pos;
        vals_plot    = vals;
    end

    % -----------------------------------------------------
    % For new plots: create overall layout
    % -----------------------------------------------------
    if ~opt.extend_plot
        figure('Color','w');
        hold on

        % optional context mesh
        if ~isempty(opt.context_mesh)
            patch( ...
                'Vertices',  double(opt.context_mesh.pos), ...
                'Faces',     double(opt.context_mesh.tri), ...
                'FaceColor', [0.85 0.75 0.65], ...
                'FaceAlpha', 0.12, ...
                'EdgeColor', 'none');
        end

        % optional reference sensor array
        if ~isempty(opt.grad)
            ft_plot_sens(opt.grad, 'orientation', false);
        end
    end

    % scatter plot
    scatter3( ...
        src_pos_plot(:,1), ...
        src_pos_plot(:,2), ...
        src_pos_plot(:,3), ...
        20, vals_plot, 'filled');

    colormap(cmap);
    clim(climits);

    cb = colorbar;
    if ~isempty(opt.display_unit)
        cb.Label.String   = opt.display_unit;
        cb.Label.FontSize = fontSizeCB + 2;
        cb.Label.FontWeight = 'bold';
    end

    axis equal off
    view([90 0])

    camlight headlight
    lighting gouraud

    if ~isempty(opt.title)
        title(opt.title, 'FontSize', fontSizeTitle, 'FontWeight', 'bold');
    end

    set(gca, ...
        'Color','w', ...
        'Box','off', ...
        'Layer','top', ...
        'FontSize',fontSizeAxes, ...
        'FontName','Arial');

    return;
end

%% =========================================================
%% SURFACE PLOT
%% =========================================================
V  = double(surface_mesh.pos);   % [Nv x 3]
F  = double(surface_mesh.tri);   % [Nf x 3]
nV = size(V,1);

% ---------------------------------------------------------
% mesh for visualization
% ---------------------------------------------------------
if isempty(opt.display_mesh)
    display_mesh = surface_mesh;
else
    display_mesh = opt.display_mesh;
end

% ---------------------------------------------------------
% nearest-neighbour interpolation
% ---------------------------------------------------------
% Assume source_location is in metres, surface_mesh.pos in mm.
% If both are already in the same unit, remove the *1000.
src_mm = src_pos * 1000;   % [nSources x 3] in mm
vert_mm = V;               % [Nv x 3] in mm

[idx_nn, dist] = knnsearch(src_mm, vert_mm);
f = double(vals(idx_nn));

% Distance threshold
dist_thresh_mm = 5; 
f(dist > dist_thresh_mm) = NaN;

% For subcortex, explicitly zero out right-hemisphere vertices
if left_only
    f(V(:,1) >= 0) = NaN;
end

valid = ~isnan(f);

% ---------------------------------------------------------
% BUILD NEIGHBOR LISTS (FAST)
% ---------------------------------------------------------
E   = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
E   = sort(E,2);
E   = unique(E,'rows');

neighbors = cell(nV,1);

for e = 1:size(E,1)
    v1 = E(e,1);
    v2 = E(e,2);

    neighbors{v1}(end+1) = v2;
    neighbors{v2}(end+1) = v1;
end

% ---------------------------------------------------------
% LAPLACIAN SMOOTHING (MASK-AWARE)
% ---------------------------------------------------------
lambda = 0.2;
nIter  = 5;

valid_idx = find(valid);

for k = 1:nIter

    f_old = f;

    for ii = 1:numel(valid_idx)

        vi = valid_idx(ii);

        neigh = neighbors{vi};
        neigh = neigh(valid(neigh));  % only valid neighbours

        if isempty(neigh)
            continue;
        end

        neigh_mean = mean(f_old(neigh), 'omitnan');

        f(vi) = f_old(vi) + lambda * (neigh_mean - f_old(vi));

    end
end

% Final cleanup
f(f < opt.mask_below) = NaN;
valid = ~isnan(f);

% ---------------------------------------------------------
% BUILD FIELDTRIP SOURCE STRUCTURE
% ---------------------------------------------------------
source_full = [];

source_full.pos  = display_mesh.pos;
source_full.tri  = display_mesh.tri;
source_full.unit = display_mesh.unit;

source_full.avg.pow = f(:);
source_full.method  = 'avg';
source_full.inside  = valid(:);

% ---------------------------------------------------------
% FIELDTRIP PLOT CONFIG
% ---------------------------------------------------------
views = {
    [-90 0],  'Sagittal'
    [90 0],   'Medial'
    [0 0],    'Coronal'
    [0 90],   'Dorsal'
    [0 -90],  'Ventral'
};

for i = 1:size(views,1)

    if ~opt.extend_plot
        figure('Color','w');
    end

    cfg = [];
    cfg.method        = 'surface';
    cfg.funparameter  = 'avg.pow';
    cfg.maskparameter = 'inside';
    cfg.surffile      = display_mesh;
    cfg.funcolormap   = cmap;
    cfg.funcolorlim   = climits;

    cfg.camlight      = 'no';
    cfg.maskstyle     = 'opacity';
    cfg.opacitymap    = 'rampup';

    ft_sourceplot(cfg, source_full);

    cb = colorbar;
    if ~isempty(opt.display_unit)
        cb.Label.String   = opt.display_unit;
        cb.Label.FontSize = fontSizeCB + 2;
        cb.Label.FontWeight = 'bold';
    end

    set(gca, 'FontSize', fontSizeAxes, 'FontName','Arial');

    view(views{i,1});

    camlight headlight;
    material dull;

    if ~isempty(opt.title)
        title(opt.title, 'FontSize', fontSizeTitle, 'FontWeight', 'bold');
    else
        title(views{i,2}, 'FontSize', fontSizeTitle, 'FontWeight', 'bold');
    end

end
end