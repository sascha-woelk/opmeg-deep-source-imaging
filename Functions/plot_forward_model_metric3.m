function plot_forward_model_metric3(vals, surface_mesh, source_pos, varargin)
    % PLOT_FORWARD_MODEL_METRIC
    % Plot a forward model metric on a surface or as a point cloud
    %
    % Required inputs:
    %   metric       - [nSources x 1] vector, cell {nAxes x 1}, or 'delta'
    %   surface_mesh - struct with .pos .tri .unit
    %   source_pos  - struct with .pos [nSources x 3]
    %
    % Optional:
    %   'plot_type'     - 'surface' or 'pointcloud'          (default: 'surface')
    %   'title'         - figure title string           (default: '')
    %   'axesNames'     - names corresponding to cell entries
    %                     (default {'R','T1','T2'})
    %   'selected_axes' - axes to include by name. If multiple are supplied,
    %                     values are averaged across axes.
    %   'clim'          - [lo hi] colorbar limits       (default: auto)
    %   'mask_above'    - values above become NaN       (default: +Inf)
    %   'mask_below'    - values below become NaN       (default: -Inf)
    %   'surface_type'  - 'cortex' or 'subcortex'       (default: 'cortex')
    %   'snr_ref'       - reference vector (for delta)
    %   'snr_test'      - test vector      (for delta)
    %   'flip_colormap' - true/false                    (default: true)
    %   'context_mesh'  - optional mesh for cloud plot
    %   'source_mask'   - logical source mask
    %   'display_mesh'  - mesh used for visualization
    %   'display_unit'  - colourbar label
    %
    % Notes:
    %   - source_mask is applied BEFORE interpolation
    %   - masked regions remain grey on surface plots
    %   - smoothing does NOT leak into masked regions

    fontSizeTitle = 24;
    fontSizeAxes  = 24;
    fontSizeCB    = 24;
    
    % =========================================================
    % INPUT PARSING
    % =========================================================
    p = inputParser;
    
    addParameter(p, 'plot_type',     'surface');
    addParameter(p, 'title',         '');
    addParameter(p, 'axesNames',     {'R','T1','T2'});   % NEW: axis names
    addParameter(p, 'selected_axes', {});                % NEW: names to average
    addParameter(p, 'clim_low',[]);
    addParameter(p, 'clim_high',[]);
    addParameter(p, 'mask_above',    +Inf);
    addParameter(p, 'mask_below',    -Inf);
    addParameter(p, 'surface_type',  'cortex');
    addParameter(p, 'snr_ref',       []);
    addParameter(p, 'snr_test',      []);
    addParameter(p, 'flip_colormap', true);
    addParameter(p, 'context_mesh',  []);
    addParameter(p, 'grad',          []);
    addParameter(p, 'source_mask',   []);
    addParameter(p, 'display_mesh',  []);  
    addParameter(p, 'display_unit',  '');
    addParameter(p, 'positive_only', false);
    addParameter(p, 'panel_label', '');
    addParameter(p, 'extend_plot',   false); % whether to create new plot or add to existing

    parse(p, varargin{:});
    opt = p.Results;
    
    left_only = strcmp(opt.surface_type, 'subcortex');
    
    % % =========================================================
    % % RESOLVE METRIC VECTOR (WITH AXIS AVERAGING BY NAME)
    % % =========================================================
    % if ischar(metric) && strcmp(metric, 'delta')
    % 
    %     assert(~isempty(opt.snr_ref) && ~isempty(opt.snr_test), ...
    %         'snr_ref and snr_test required for delta');
    % 
    %     vals = opt.snr_test(:) - opt.snr_ref(:);
    % 
    % elseif iscell(metric)
    % 
    %     % Determine which axes to use by name
    %     if isempty(opt.selected_axes)
    %         selected_axes = opt.axesNames;
    %     else
    %         selected_axes = opt.selected_axes;
    %     end
    % 
    %     axis_idx = find(ismember(opt.axesNames, selected_axes));
    % 
    %     if isempty(axis_idx)
    %         error('Selected axes not found.');
    %     end
    % 
    %     % Collect values from selected axes
    %     vals_all = [];
    %     for ia = axis_idx(:)'
    %         v = metric{ia};
    %         if isrow(v)
    %             v = v(:);
    %         end
    %         % If each entry has multiple orientation columns, average them first
    %         if size(v,2) > 1
    %             v = mean(abs(v), 2, 'omitnan');
    %         end
    %         vals_all = [vals_all, v(:)];
    %     end
    % 
    %     % Average across selected axes
    %     vals = mean(abs(vals_all), 2, 'omitnan');
    % 
    % else
    % 
    %     vals = metric(:);
    %     % If metric has multiple orientation columns, average them
    %     if size(vals,2) > 1
    %         vals = mean(abs(vals), 2, 'omitnan');
    %     end
    %     vals = vals(:);
    % 
    % end
    
    % =========================================================
    % APPLY THRESHOLD MASK
    % =========================================================
    vals(vals > opt.mask_above) = NaN;
    vals(vals < opt.mask_below) = NaN;
    
    % =========================================================
    % APPLY SOURCE MASK
    % =========================================================
    if ~isempty(opt.source_mask)
    
        mask = logical(opt.source_mask(:));
    
        assert(numel(mask) == numel(vals), ...
            'source_mask must match number of sources');
    
        vals(~mask) = NaN;
    
    end
    
    % =========================================================
    % COLORMAP
    % =========================================================
    % Sequential colour scale for positive SNR improvements
    cmap = plasma(256);
    % cmap = flipud(brewermap(256, '*RdBu'));
    
    if opt.flip_colormap
        cmap = flipud(cmap);
    end
    
    % =========================================================
    % COLOR LIMITS
    % =========================================================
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
        valid_vals = vals(~isnan(vals));
    
        if isempty(valid_vals)
            climits = [0 1];
        else
            climits = [min(valid_vals) max(valid_vals)];
        end
    
    end
    
    src_pos = double(source_pos);
    
    % =========================================================
    % POINT CLOUD PLOT
    % =========================================================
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
        if ~ opt.extend_plot

            figure('Color','w');
            hold on
    
            % -----------------------------------------------------
            % optional context mesh
            % -----------------------------------------------------
            if ~isempty(opt.context_mesh)
        
                patch( ...
                    'Vertices',  double(opt.context_mesh.pos), ...
                    'Faces',     double(opt.context_mesh.tri), ...
                    'FaceColor', [0.85 0.75 0.65], ...
                    'FaceAlpha', 0.12, ...
                    'EdgeColor', 'none');
        
            end
    
            % -----------------------------------------------------
            % optional reference (standard) sensor array
            % -----------------------------------------------------
            if ~isempty(opt.grad)
    
                ft_plot_sens(opt.grad, 'orientation', false);
    
            end

        end

        % -----------------------------------------------------
        % scatter plot
        % -----------------------------------------------------
        scatter3( ...
            src_pos_plot(:,1), ...
            src_pos_plot(:,2), ...
            src_pos_plot(:,3), ...
            20, vals_plot, 'filled');
    
        colormap(cmap);

        if ~isempty(opt.clim_low) & ~isempty(opt.clim_high)
            climits = [
                opt.clim_low
                opt.clim_high
            ];
            clim(climits);
    
        elseif ~isempty(opt.clim_low)
            climits = [
                opt.clim_low
                max(vals,[],'omitnan')
            ];
            clim(climits);
            
        end
    
        cb = colorbar;
        if ~isempty(opt.display_unit)
            cb.Label.String = opt.display_unit;
            cb.Label.FontSize = fontSizeCB + 2;
            cb.Label.FontWeight = 'bold';
        end
    
        axis equal off
        view([90 0])
    
        camlight headlight
        lighting gouraud
    
        if ~isempty(opt.title)
            title(opt.title, 'FontSize', fontSizeTitle, 'FontWeight', 'bold')
        end
       set(gca,...
            'Color','w',...
            'Box','off',...
            'Layer','top',...
            'FontSize',fontSizeAxes,...
            'FontName','Arial');
    
        return
    end
    
    % =========================================================
    % SURFACE PLOT
    % =========================================================
    V  = double(surface_mesh.pos);
    F  = double(surface_mesh.tri);
    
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
    % adjacency matrix
    % ---------------------------------------------------------
    E   = [F(:,[1 2]); F(:,[2 3]); F(:,[3 1])];
    E   = sort(E,2);
    E   = unique(E,'rows');
    
    ii = E(:,1);
    jj = E(:,2);
    
    A = sparse([ii;jj], [jj;ii], 1, nV, nV);
    
    % ---------------------------------------------------------
    % subcortex left hemisphere only
    % ---------------------------------------------------------
    if left_only
    
        keep    = src_pos(:,1) < 0;
    
        src_pos = src_pos(keep,:);
        vals    = vals(keep);
    
    end
    
    % ---------------------------------------------------------
    % nearest-neighbor interpolation
    % ---------------------------------------------------------
    idx_nn = knnsearch(src_pos, V);
    
    f = double(vals(idx_nn));
    
    % ---------------------------------------------------------
    % remove right hemisphere vertices for subcortex
    % BEFORE smoothing
    % ---------------------------------------------------------
    if left_only
        f(V(:,1) >= 0) = NaN;
    end
    
    % ---------------------------------------------------------
    % valid vertices
    % ---------------------------------------------------------
    valid = ~isnan(f);
    
    % % =========================================================
    % % LAPLACIAN SMOOTHING (MASK-AWARE)
    % % =========================================================
    % lambda = 0.5;
    % nIter  = 5;
    % 
    % valid_idx = find(valid);
    % 
    % for k = 1:nIter
    % 
    %     f_old = f;
    % 
    %     for vi = valid_idx'
    % 
    %         neigh = find(A(vi,:));
    % 
    %         % only valid neighbors
    %         neigh = neigh(valid(neigh));
    % 
    %         if isempty(neigh)
    %             continue
    %         end
    % 
    %         neigh_mean = mean(f_old(neigh), 'omitnan');
    % 
    %         f(vi) = f_old(vi) + lambda * (neigh_mean - f_old(vi));
    % 
    %     end
    % end
    
    % =========================================================
    % BUILD NEIGHBOR LISTS (FAST)
    % =========================================================
    neighbors = cell(nV,1);
    
    for e = 1:size(E,1)
    
        v1 = E(e,1);
        v2 = E(e,2);
    
        neighbors{v1}(end+1) = v2;
        neighbors{v2}(end+1) = v1;
    
    end
    
    % =========================================================
    % LAPLACIAN SMOOTHING
    % =========================================================
    lambda = 0.2;
    nIter  = 3;
    
    valid_idx = find(valid);
    
    for k = 1:nIter
    
        f_old = f;
    
        for ii = 1:numel(valid_idx)
    
            vi = valid_idx(ii);
    
            neigh = neighbors{vi};
    
            neigh = neigh(valid(neigh));
    
            if isempty(neigh)
                continue
            end
    
            neigh_mean = mean(f_old(neigh), 'omitnan');
    
            f(vi) = f_old(vi) + lambda * (neigh_mean - f_old(vi));
    
        end
    end
    
    % =========================================================
    % FINAL CLEANUP
    % =========================================================
    f(f < opt.mask_below) = NaN;
    
    valid = ~isnan(f);
    
    % =========================================================
    % BUILD FIELDTRIP SOURCE STRUCTURE
    % =========================================================
    source_full = [];
    
    source_full.pos  = display_mesh.pos;
    source_full.tri  = display_mesh.tri;
    source_full.unit = display_mesh.unit;
    
    source_full.avg.pow = f(:);
    
    source_full.method  = 'avg';
    
    source_full.inside  = valid(:);
    
    % =========================================================
    % FIELDTRIP PLOT CONFIG
    % =========================================================
    % SURFACE PLOTTING
    
    % views = {
    %     [-90 0],  'Lateral'
    %     [90 0],   'Medial'
    %     [0 -90],  'Ventral'
    % };
    % 
    % for i = 1:size(views,1)
    % 
    %     figure('Color','w');
    % 
    %     % Draw full anatomical surface in grey
    %     patch( ...
    %         'Vertices', double(display_mesh.pos), ...
    %         'Faces', double(display_mesh.tri), ...
    %         'FaceColor', [0.65 0.65 0.65], ...
    %         'EdgeColor', 'none', ...
    %         'FaceLighting', 'gouraud');
    % 
    %     hold on;
    % 
    %     % Overlay positive SNR differences
    %     % NaNs are transparent
    %     overlayValues = f(:);
    %     overlayValues(overlayValues <= 0) = NaN;
    % 
    %     if any(isfinite(overlayValues))
    % 
    %         % RGB colours for valid improvement values
    %         normalized = (overlayValues - climits(1)) / ...
    %                      (climits(2) - climits(1));
    % 
    %         normalized = min(max(normalized,0),1);
    % 
    %         colorIdx = 1 + round(normalized * (size(cmap,1)-1));
    % 
    %         vertexColors = zeros(numel(overlayValues),3);
    % 
    %         validOverlay = isfinite(overlayValues);
    % 
    %         vertexColors(validOverlay,:) = ...
    %             cmap(colorIdx(validOverlay),:);
    % 
    %         % Use per-vertex transparency
    %         alphaValues = double(validOverlay);
    % 
    %         patch( ...
    %             'Vertices', double(display_mesh.pos), ...
    %             'Faces', double(display_mesh.tri), ...
    %             'FaceVertexCData', vertexColors, ...
    %             'FaceColor', 'interp', ...
    %             'FaceVertexAlphaData', alphaValues, ...
    %             'FaceAlpha', 'interp', ...
    %             'AlphaDataMapping', 'none', ...
    %             'EdgeColor', 'none', ...
    %             'FaceLighting', 'gouraud');
    % 
    %     end
    % 
    %     axis equal off;
    %     view(views{i,1});
    % 
    %     % Match camera angle across views
    %     camva(5.65);
    % 
    %     camlight headlight;
    %     lighting gouraud;
    %     material dull;
    % 
    %     colormap(cmap);
    %     clim(climits);
    % 
    %     % Set font properties for the current axes
    %     ax = gca;
    % 
    %     ax.FontName = 'Arial';
    %     ax.FontSize = fontSizeAxes;
    % 
    %     % Colour bar
    %     cb = colorbar;
    %     cb.FontName = 'Arial';
    %     cb.FontSize = fontSizeCB;
    % 
    %     cb.Label.String = '\DeltaSNR (dB)';
    %     cb.Label.FontName = 'Arial';
    %     cb.Label.FontSize = fontSizeCB + 2;
    %     cb.Label.FontWeight = 'bold';
    % 
    %     % View title
    %     title(views{i,2}, ...
    %         'FontName', 'Arial', ...
    %         'FontSize', fontSizeTitle, ...
    %         'FontWeight', 'bold');
    % 
    % end

    %% Three views in one figure, with shared colourbar

    views = {
        [-90 0],  'Lateral'
        [90 0],   'Medial'
        [0 -90],  'Ventral'
    };
    
    figure('Color','w', ...
           'Position',[100 100 1200 500]);
    
    t = tiledlayout(1,3, ...
        'TileSpacing','compact', ...
        'Padding','compact');
    
    for i = 1:size(views,1)
    
        ax = nexttile(t,i);
        hold(ax,'on');
    
        % -------------------------------------------------
        % Grey anatomical background
        % -------------------------------------------------
        patch(ax, ...
            'Vertices', double(display_mesh.pos), ...
            'Faces', double(display_mesh.tri), ...
            'FaceColor', [0.78 0.78 0.78], ...
            'EdgeColor', 'none', ...
            'FaceLighting', 'gouraud');
    
        % -------------------------------------------------
        % Positive SNR overlay
        % -------------------------------------------------
        overlayValues = f(:);
        
        % Optionally display only positive SNR differences
        if opt.positive_only
            overlayValues(overlayValues <= 0) = NaN;
        end
    
        validOverlay = isfinite(overlayValues);
    
        if any(validOverlay)
    
            normalized = (overlayValues - climits(1)) / ...
                         (climits(2) - climits(1));
    
            normalized = min(max(normalized,0),1);
    
            colorIdx = 1 + round( ...
                normalized * (size(cmap,1)-1));
    
            vertexColors = zeros(numel(overlayValues),3);
    
            vertexColors(validOverlay,:) = ...
                cmap(colorIdx(validOverlay),:);
    
            alphaValues = double(validOverlay);
    
            patch(ax, ...
                'Vertices', double(display_mesh.pos), ...
                'Faces', double(display_mesh.tri), ...
                'FaceVertexCData', vertexColors, ...
                'FaceColor', 'interp', ...
                'FaceVertexAlphaData', alphaValues, ...
                'FaceAlpha', 'interp', ...
                'AlphaDataMapping', 'none', ...
                'EdgeColor', 'none', ...
                'FaceLighting', 'gouraud');
        end
    
        % -------------------------------------------------
        % Camera and appearance
        % -------------------------------------------------
        axis(ax,'equal');
        axis(ax,'off');
    
        view(ax,views{i,1});
    

        camproj(ax,'orthographic');
        % 
        % % Adjust zoom separately for each view
        % if i <= 2
        %     camva(ax,4.5);    % Lateral and medial: zoom in
        % else
        %     camva(ax,5.65);   % Ventral: unchanged
        % end

        camva(ax,5.65); 
            
        camlight(ax,'headlight');
        lighting(ax,'gouraud');
        material(ax,'dull');
    
        colormap(ax,cmap);
        clim(ax,climits);
    
        ax.FontName = 'Arial';
        ax.FontSize = fontSizeAxes;
    
        % title(ax,views{i,2}, ...
        %     'FontName','Arial', ...
        %     'FontSize',fontSizeTitle, ...
        %     'FontWeight','bold');
    
    end
    
    %% One shared colour bar
    
    cb = colorbar(ax,'eastoutside');
    cb.Layout.Tile = 'east';
    
    cb.FontName = 'Arial';
    cb.FontSize = fontSizeCB;
    
    cb.Label.String = opt.display_unit;
    cb.Label.FontName = 'Arial';
    cb.Label.FontSize = fontSizeCB + 2;
    cb.Label.FontWeight = 'bold';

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