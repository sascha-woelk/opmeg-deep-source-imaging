function plot_forward_model_metric(metric, surface_mesh, sourcemodel, varargin)
    % PLOT_FORWARD_MODEL_METRIC
    % Plot a forward model metric on a surface or as a point cloud
    %
    % Required inputs:
    %   metric       - [nSources x 1] vector, cell {nAxes x 1}, or 'delta'
    %   surface_mesh - struct with .pos .tri .unit
    %   sourcemodel  - struct with .pos [nSources x 3]
    %
    % Optional:
    %   'plot_type'     - 'surface' or 'pointcloud'          (default: 'surface')
    %   'title'         - figure title string           (default: '')
    %   'axis_idx'      - which CC/RE cell axis to use  (default: 1)
    %   'clim'          - [lo hi] colorbar limits       (default: auto)
    %   'mask_above'    - values above become NaN       (default: +Inf)
    %   'mask_below'    - values below become NaN       (default: -Inf)
    %   'surface_type'  - 'cortex' or 'subcortex'       (default: 'cortex')
    %   'snr_ref'       - reference vector (for delta)
    %   'snr_test'      - test vector      (for delta)
    %   'flip_colormap' - true/false                    (default: true)
    %   'context_mesh'  - optional mesh for cloud plot
    %   'source_mask'   - logical source mask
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
    addParameter(p, 'axis_idx',      1);
    addParameter(p, 'clim',          []);
    addParameter(p, 'mask_above',    +Inf);
    addParameter(p, 'mask_below',    -Inf);
    addParameter(p, 'surface_type',  'cortex');
    addParameter(p, 'snr_ref',       []);
    addParameter(p, 'snr_test',      []);
    addParameter(p, 'flip_colormap', true);
    addParameter(p, 'context_mesh',  []);
    addParameter(p, 'source_mask',   []);
    addParameter(p, 'display_mesh', []);  
    addParameter(p, 'display_unit', []);
    
    parse(p, varargin{:});
    opt = p.Results;
    
    left_only = strcmp(opt.surface_type, 'subcortex');
    
    % =========================================================
    % RESOLVE METRIC VECTOR
    % =========================================================
    if ischar(metric) && strcmp(metric, 'delta')
    
        assert(~isempty(opt.snr_ref) && ~isempty(opt.snr_test), ...
            'snr_ref and snr_test required for delta');
    
        vals = opt.snr_test(:) - opt.snr_ref(:);
    
    elseif iscell(metric)
    
        vals = metric{opt.axis_idx}(:);
    
    else
    
        vals = metric(:);
    
    end
    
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
    if opt.flip_colormap
        cmap = flipud(jet);
    else
        cmap = jet;
    end
    
    % =========================================================
    % COLOR LIMITS
    % =========================================================
    if ~isempty(opt.clim)
    
        clim_vals = opt.clim;
    
    else
    
        valid_vals = vals(~isnan(vals));
    
        if isempty(valid_vals)
            clim_vals = [0 1];
        else
            clim_vals = [min(valid_vals) max(valid_vals)];
        end
    
    end
    
    src_pos = double(sourcemodel.pos);
    
    % =========================================================
    % POINT CLOUD PLOT
    % =========================================================
    if strcmp(opt.plot_type, 'pointcloud')
    
        if left_only
    
            keep = src_pos(:,1) < 0;
    
            src_pos_plot = src_pos(keep, :);
            vals_plot    = vals(keep);
    
        else
    
            src_pos_plot = src_pos;
            vals_plot    = vals;
    
        end
    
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
        % scatter plot
        % -----------------------------------------------------
        scatter3( ...
            src_pos_plot(:,1), ...
            src_pos_plot(:,2), ...
            src_pos_plot(:,3), ...
            25, vals_plot, 'filled');
    
        colormap(cmap);
        clim(clim_vals);
    
        cb = colorbar;

        if ~isempty(opt.display_unit)
            cb.Label.String = sprintf('%s', cb.Label.String, opt.display_unit);
            cb.Label.FontSize = fontSizeCB + 2;
            cb.Label.FontWeight = 'bold';
        end
    
        axis equal off
        view([-90 0])
    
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
    nIter  = 5;
    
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
    cfg = [];
    
    cfg.method          = 'surface';
    
    cfg.funparameter    = 'avg.pow';
    cfg.maskparameter   = 'inside';
    
    cfg.surffile        = display_mesh;
    
    cfg.funcolormap     = cmap;
    cfg.funcolorlim     = clim_vals;
    
    cfg.camlight        = 'yes';
    
    % makes masked regions grey / transparent
    cfg.maskstyle       = 'opacity';
    cfg.opacitymap      = 'rampup';
    
    % =========================================================
    % PLOT
    % =========================================================
    
    % view([-90 0]);
    % 
    % camlight();
    % 
    % material dull
    % 
    % if ~isempty(opt.title)
    %     title(opt.title);
    % end


    views = {
        [-90 0],  'Sagittal'
        [90 0],   'Medial'
        [0 0],    'Coronal'
        [0 90],   'Dorsal'
        [0 -90],  'Ventral'
    };
    
    for i = 1:size(views,1)
    
        figure('Color','w');
    
        cfg = [];
        cfg.method        = 'surface';
        cfg.funparameter  = 'avg.pow';
        cfg.maskparameter = 'inside';
        cfg.surffile      = display_mesh;
        cfg.funcolormap   = cmap;
        cfg.funcolorlim   = clim_vals;
    
        cfg.camlight      = 'no';
        cfg.maskstyle     = 'opacity';
        cfg.opacitymap    = 'rampup';
    
        ft_sourceplot(cfg, source_full);

        cb = colorbar;

        if ~isempty(opt.display_unit)
            cb.Label.String = sprintf('%s', opt.display_unit);
            cb.Label.FontSize = fontSizeCB + 2;
            cb.Label.FontWeight = 'bold';
        end

        set(gca, 'FontSize', fontSizeAxes, 'FontName','Arial')
    
        view(views{i,1});
    
        camlight headlight
        material dull
    
        title(views{i,2});
    
    end