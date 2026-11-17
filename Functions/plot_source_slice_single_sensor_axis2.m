function plot_source_slice_single_sensor_axis2(input_signal, source_pos, varargin)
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
%   'bilateral'     : mirror left hemisphere to right 0(default true)
%
%   'display_unit'  : colourbar label

fontSizeTitle = 18;
fontSizeAxes  = 14;
fontSizeCB    = 20;

% -------------------------
% Parse inputs
% -------------------------
p = inputParser;

addParameter(p,'bilateral',true);
addParameter(p,'display_unit','');
addParameter(p,'flip_colormap',false);
addParameter(p,'clim_low',[]);
addParameter(p,'clim_high',[]);
addParameter(p,'outline',[]);
addParameter(p,'colorbar',[]);
addParameter(p,'selected_axes',{'x','y','z'});
addParameter(p,'n_slices',3);
addParameter(p,'mri_file','');
addParameter(p,'mri_alpha',0.85);
addParameter(p,'mri_margin_mm',5);
addParameter(p,'source_mask',[]);
addParameter(p,'outline_atlas','');
addParameter(p,'outline_ids',[]);
addParameter(p,'sagittal_slices_mm',[-4 -16 -28]);
addParameter(p,'positive_only', false);
addParameter(p,'panel_label','');

parse(p,varargin{:});
opt = p.Results;

%% Load MRI underlay
useMRI = ~isempty(opt.mri_file);

if useMRI
    % mri = ft_read_mri(opt.mri_file);
    % mri = ft_convert_units(mri,'mm');
    % 
    % % MRI voxel coordinates -> world coordinates (mm)
    % M = double(mri.transform);
    % 
    % % World coordinates -> MATLAB voxel indices
    % invM = inv(M);
    % 
    % vol = double(mri.anatomy);
    % 
    % % Robust display intensity range
    % intensityLimits = prctile(vol(isfinite(vol)),[1 99]);
    

    info = niftiinfo(opt.mri_file);
    
    vol = double(niftiread(info));
    
    % MATLAB's affine maps voxel coordinates to world coordinates.
    % Check that this world space matches your source coordinates.
    M = double(info.Transform.T);
    
    % Convert metres to millimetres if necessary
    if isfield(info, 'SpaceUnits') && ...
            strcmpi(info.SpaceUnits, 'Meter')
        M(4,1:3) = M(4,1:3) * 1000;
        M(1:3,1:3) = M(1:3,1:3) * 1000;
    end
    
    % MATLAB niftiinfo uses row-vector affine convention.
    % Transpose to match the column-vector convention below.
    invM = inv(M');
    
    intensityLimits = prctile(vol(isfinite(vol)),[1 99]);
end

%% Optional atlas outline

useOutline = ~isempty(opt.outline_atlas);

if useOutline

    segInfo = niftiinfo(opt.outline_atlas);
    segVol = double(niftiread(segInfo));

    % Voxel-to-world transformation
    segTransform = double(segInfo.Transform.T)';

    if strcmpi(segInfo.SpaceUnits,'Meter')
        segTransform(1:3,:) = ...
            segTransform(1:3,:) * 1000;
    end

    invSegTransform = inv(segTransform);

    % Select anatomical labels
    if isempty(opt.outline_ids)
        % Default: all nonzero atlas labels
        outlineMask = segVol > 0;
    else
        % Only specified anatomical labels
        outlineMask = ismember(segVol,opt.outline_ids);
    end

end

%% -------------------------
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
% vals_left = input_signal;
% vals_left = vals_left(:);

vals_left = double(input_signal(:));

% Apply source mask before bilateral mirroring
if ~isempty(opt.source_mask)

    mask = logical(opt.source_mask(:));

    assert(numel(mask) == numel(vals_left), ...
        'source_mask must match the number of sources');

    vals_left(~mask) = NaN;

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

% % Global XY limits (same for every subplot)
global_limits = {
    [min(y) max(y)], [min(z) max(z)]   % X slice
    [min(x) max(x)], [min(z) max(z)]   % Y slice
    [min(x) max(x)], [min(y) max(y)]   % Z slice
};

% Expand slice boundaries for MRI display

if useMRI

    margin = opt.mri_margin_mm / 1000;  % mm -> metres

    for k = 1:3
        global_limits{k,1} = global_limits{k,1} + [-margin margin];
        global_limits{k,2} = global_limits{k,2} + [-margin margin];
    end

end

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

% pct = linspace(28, 72, opt.n_slices);
pct = linspace(25, 75, opt.n_slices);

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

% Override sagittal slices (x coordinates)
if ismember(1, axis_idx)

    targetX = opt.sagittal_slices_mm(:) / 1000;

    assert(numel(targetX) == opt.n_slices, ...
        'Number of sagittal coordinates must match n_slices.');

    levels = unique(x);

    slice_levels{1} = zeros(1,opt.n_slices);

    for k = 1:opt.n_slices
        [~,j] = min(abs(levels-targetX(k)));
        slice_levels{1}(k) = levels(j);
    end
end

% -------------------------
% Figure / layout
% -------------------------
figure('Color','w');

% t = tiledlayout(numel(axis_idx), opt.n_slices,...
%     'TileSpacing','none',...
%     'Padding','tight');

% Manual layout (normalised figure coordinates)
nRows = numel(axis_idx);
nCols = opt.n_slices;

left   = 0.05; 
right  = 0.82;
bottom = 0.055;
top    = 0.89;

gapX = 0.006;  % Horizontal gap between images
gapY = 0.05;   % Vertical gap, including room for titles

panelW = (right-left-(nCols-1)*gapX)/nCols;
panelH = (top-bottom-(nRows-1)*gapY)/nRows;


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
        % ax_plot = nexttile;

        pos = [
            left + (s-1)*(panelW+gapX), ...
            top - ia*panelH - (ia-1)*gapY, ...
            panelW, panelH
        ];
        
        ax_plot = axes('Units','normalized','Position',pos);

        hold(ax_plot,'on');

        %% Structural MRI background

        if useMRI
        
            % Existing plotting axes are in metres
            horizontalLimits = global_limits{ax,1};
            verticalLimits   = global_limits{ax,2};
        
            nPixels = 300;
        
            u = linspace(horizontalLimits(1), ...
                         horizontalLimits(2),nPixels);
        
            vGrid = linspace(verticalLimits(1), ...
                             verticalLimits(2),nPixels);
        
            [U,V] = meshgrid(u,vGrid);
        
            % Construct 3D world coordinates for current slice
            xyz = zeros(numel(U),3);
        
            other_axes = setdiff(1:3,ax);
        
            xyz(:,ax) = level;
            xyz(:,other_axes(1)) = U(:);
            xyz(:,other_axes(2)) = V(:);
        
            % Convert metres to millimetres
            xyz = xyz * 1000;
        
            % Convert world coordinates to MRI voxel indices
            vox = invM * [xyz ones(size(xyz,1),1)]';
        
            % Sample the MRI
            sliceIntensity = interpn( ...
                vol, ...
                vox(1,:),vox(2,:),vox(3,:), ...
                'linear',NaN);
        
            sliceIntensity = reshape(sliceIntensity,size(U));
        
            % Map to grayscale RGB explicitly
            % This prevents the Plasma colormap recolouring the MRI
            grey = (sliceIntensity-intensityLimits(1)) / ...
                   diff(intensityLimits);
        
            grey = min(max(grey,0),1);
            grey(~isfinite(grey)) = 0;
        
            rgb = repmat(grey,1,1,3);
        
            hMRI = image(ax_plot, ...
                'XData',[u(1) u(end)], ...
                'YData',[vGrid(1) vGrid(end)], ...
                'CData',rgb);
        
            set(ax_plot,'YDir','normal');
        
            hMRI.AlphaData = opt.mri_alpha * ...
                double(isfinite(sliceIntensity));
        
        end

        % Combined subcortex outline

        %% Anatomical outline
        
        if useOutline
        
            segVox = invSegTransform * ...
                [xyz ones(size(xyz,1),1)]';
        
            segSlice = interpn( ...
                double(outlineMask), ...
                segVox(1,:),segVox(2,:),segVox(3,:), ...
                'nearest',0);
        
            segSlice = reshape(segSlice,size(U));
        
            contour(ax_plot,U,V,double(segSlice),[0.5 0.5], ...
                'LineColor',[0.25 0.25 0.25], ...
                'LineWidth',1.0);
        
        end

        % Grey background for sources with no positive improvement
        if opt.positive_only
        
            % Colour only positive SNR differences
            isOverlay = isfinite(v) & v > 0;
            isBackground = isfinite(v) & v <= 0;
        
        else
        
            % Colour both positive and negative SNR differences
            isOverlay = isfinite(v);
            isBackground = false(size(v));
        
        end
        
        % Grey background for non-improved sources (without MRI)
        if ~useMRI
        
            scatter(ax_plot, ...
                pts(isBackground,1), ...
                pts(isBackground,2), ...
                50, ...
                [0.78 0.78 0.78], ...
                'o', 'filled', ...
                'MarkerEdgeColor','none');
        
        end
        
        % Coloured SNR differences
        scatter(ax_plot, ...
            pts(isOverlay,1), ...
            pts(isOverlay,2), ...
            50, ...
            v(isOverlay), ...
            'o', 'filled', ...
            'MarkerFaceAlpha',0.7, ...
            'MarkerEdgeColor','none');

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

cmap = plasma(256);

if opt.flip_colormap
    % colormap(flipud(inferno))
    cmap = flipud(cmap);
else
    % colormap(inferno)
end

colormap(gcf,cmap);

% Colorbar
% if opt.colorbar
%     ax_cb = axes('Position',[0 0 1 1],...
%                  'Visible','off');
%     % Flip colormap
%     if opt.flip_colormap
%         colormap(ax_cb, flipud(inferno));
%     else
%         colormap(ax_cb, inferno);
%     end
% 
%     clim(ax_cb, climits);
% 
%     cb = colorbar(ax_cb);
%     cb.Position = [0.94 0.2 0.01 0.6];
%     cb.FontSize = fontSizeCB;
%     cb.FontName = 'Arial';
% 
%     if ~isempty(opt.display_unit)
%         cb.Label.String = opt.display_unit;
%         cb.Label.FontSize = fontSizeCB + 2;
%         cb.Label.FontWeight = 'bold';
%     end
% end

% Shared colour bar
if opt.colorbar

    % cb = colorbar(ax_plot, 'eastoutside');
    % cb.Layout.Tile = 'east';

    axPos = ax_plot.Position;

    cb = colorbar(ax_plot,'eastoutside');
    cb.Units = 'normalized';
    cb.Position = [0.825 0.12 0.025 0.75];
    
    ax_plot.Position = axPos;

    cb.FontName = 'Arial';
    cb.FontSize = fontSizeCB;
    cb.TickDirection = 'out';

    if ~isempty(opt.display_unit)
        cb.Label.String = opt.display_unit;
        cb.Label.FontSize = fontSizeCB + 2;
        cb.Label.FontWeight = 'bold';
        cb.Label.FontName = 'Arial';
    end

end

% Panel label (top-left)
if ~isempty(opt.panel_label)
    annotation(gcf,'textbox',[0.015 0.925 0.08 0.07], ...
        'String',opt.panel_label, ...
        'FontSize',28, ...
        'FontWeight','bold', ...
        'FontName','Arial', ...
        'EdgeColor','none', ...
        'Margin',0, ...
        'VerticalAlignment','middle', ...
        'FitBoxToText','on');
end

end