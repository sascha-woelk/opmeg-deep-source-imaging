function plot_source_slice(s_pT, sourcemodel_sel, varargin)
% PLOT MULTIPLE SOURCE SLICES (XY planes at different Z levels)
%
% plot_mode:
%   'interpolated' (default) - scatteredInterpolant
%   'grid'                   - direct grid mapping (no interpolation)

% -------------------------
% Parse inputs
% -------------------------
p = inputParser;

addParameter(p,'grid_size',200);
addParameter(p,'slice_tol',1e-5);
addParameter(p,'method','natural');
addParameter(p,'smooth_iter',0);
addParameter(p,'lambda',0.2);
addParameter(p,'plot_mode','interpolated');
addParameter(p,'bilateral', true);
addParameter(p,'display_unit', '');
addParameter(p,'axis_idx', 1);

parse(p,varargin{:});
opt = p.Results;

% -------------------------
% Extract data
% -------------------------
pos_left  = sourcemodel_sel.pos;
vals_left = s_pT(opt.axis_idx);
vals_left = vals_left{:};

if opt.bilateral

    % Mirror positions to right hemisphere
    pos_right = pos_left;
    pos_right(:,1) = pos_left(:,1) * -1;
    pos = [pos_left; pos_right];
    
    % Copy mirrored values
    vals = [vals_left; vals_left];

else

    pos = pos_left;
    vals = vals_left;

end

x = pos(:,1);
y = pos(:,2);
z = pos(:,3);

x = round(pos(:,1),4);
y = round(pos(:,2),4);
z = round(pos(:,3),4);

% -------------------------
% White background (figure)
% -------------------------
figure('Color','w','InvertHardcopy','off');
set(gcf,'Color','w');

% -------------------------
% Shared color limits
% -------------------------
climits = [min(vals,[],'omitnan') max(vals,[],'omitnan')];
% climits = [quantile(vals(:),.10), quantile(vals(:),.90)];

% -------------------------
% Choose horizontal slices
% -------------------------
z_levels = unique(z);

pct = 10:10:90; 
idx_levels = round((pct/100)*(numel(z_levels)-1)) + 1;
idx_levels = max(1,min(numel(z_levels),idx_levels));

z_slices = z_levels(idx_levels);

% -------------------------
% Layout
% -------------------------
nSlices = numel(z_slices);
nCols = 3;
nRows = ceil(nSlices/nCols);

for s = 1:nSlices

    z0 = z_slices(s);

    % -------------------------
    % Slice selection
    % -------------------------
    idx = abs(z - z0) < opt.slice_tol;

    pts = [x(idx), y(idx)];
    v   = vals(idx);

    if isempty(v)
        warning('No points near z = %.4f', z0);
        continue
    end

    % -------------------------
    % Build slice image
    % -------------------------
    switch lower(opt.plot_mode)

        case 'interpolated'

            gx = linspace(min(pts(:,1)), max(pts(:,1)), opt.grid_size);
            gy = linspace(min(pts(:,2)), max(pts(:,2)), opt.grid_size);

            [Xq, Yq] = meshgrid(gx, gy);

            F = scatteredInterpolant(pts(:,1), pts(:,2), v, ...
                                     opt.method, 'none');

            Vq = F(Xq, Yq);

            x_plot = gx;
            y_plot = gy;

        case 'grid'

            ux = unique(pts(:,1));
            uy = unique(pts(:,2));

            Vq = nan(numel(uy), numel(ux));

            [~, ix] = ismember(pts(:,1), ux);
            [~, iy] = ismember(pts(:,2), uy);

            Vq(sub2ind(size(Vq), iy, ix)) = v;

            x_plot = ux;
            y_plot = uy;

        otherwise
            error('plot_mode must be ''interpolated'' or ''grid''.');
    end

    % -------------------------
    % Optional smoothing
    % -------------------------
    for it = 1:opt.smooth_iter

        Vold = Vq;
        Vnew = Vq;

        for i = 2:size(Vq,1)-1
            for j = 2:size(Vq,2)-1

                neigh = [
                    Vold(i-1,j)
                    Vold(i+1,j)
                    Vold(i,j-1)
                    Vold(i,j+1)
                ];

                neigh = neigh(~isnan(neigh));

                if isempty(neigh) || isnan(Vold(i,j))
                    continue
                end

                Vnew(i,j) = Vold(i,j) + ...
                    opt.lambda * (mean(neigh) - Vold(i,j));

            end
        end

        Vq = Vnew;
    end

    % -------------------------
    % Plot
    % -------------------------
    % subplot(nRows, nCols, s)
    % 
    % imagesc(x_plot, y_plot, Vq)
    % 
    % set(gca,'Color','w');      % axes background = white
    % set(gca,'Layer','top');    % keeps axes on top
    % set(gcf,'Color','w');      % figure background = white
    % set(gca,'YDir','normal')
    % colormap(jet)
    % set(gca,'Color','w')
    % 
    % axis equal tight
    % 
    % % WHITE BACKGROUND (axes)
    % set(gca,'Color','w','Box','off','Layer','top')
    % 
    % clim(climits)
    % colormap(jet)
    % 
    % colorbar
    % 
    % xlabel('X (m)')
    % ylabel('Y (m)')
    % title(sprintf('z = %.3f m', z0))


    subplot(nRows, nCols, s)

    switch lower(opt.plot_mode)

        case 'interpolated'

            h = imagesc(x_plot, y_plot, Vq);
            
            set(gca,'YDir','normal')
            axis equal tight
            
            % FORCE WHITE BACKGROUND
            set(gca,'Color','w','Box','off','Layer','top')
            set(gcf,'Color','w')
            
            % CRITICAL: prevent NaNs being rendered as color
            set(h, 'AlphaData', ~isnan(Vq))
            
            clim(climits)
            colormap(jet)
            colorbar
            
            xlabel('X (m)')
            ylabel('Y (m)')
            title(sprintf('z = %.3f m', z0))

        case 'grid'

            scatter(pts(:,1), pts(:,2), 100, v, 's', 'filled');

            axis equal tight
            axis off
            xlim([min(x) max(x)])
            ylim([min(y) max(y)])
            
            set(gca,'Color','w','Box','off','Layer','top')

            % clim([0, climits(2)])
            clim(climits)
            % colormap(jet)
            cb = colorbar;

            if ~isempty(opt.display_unit)
                cb.Label.String = sprintf('%s %s', cb.Label.String, opt.display_unit);
            end
            
            xlabel('X (m)')
            ylabel('Y (m)')
            title(sprintf('z = %.3f m', z0))

        otherwise
            error('plot_mode must be ''interpolated'' or ''grid''.');

    end

end
end