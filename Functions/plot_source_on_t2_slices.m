function plot_source_on_t2_slices(input_signal, source_pos, t2_mri, varargin)
% PLOT_SOURCE_ON_T2_SLICES
%
% Simple overlay of source values on T2 slices.
% - source_pos and t2_mri are assumed to be in the SAME coordinate system.
% - No transforms; direct indexing into anatomy.
%
% Inputs:
%   input_signal : source values (N x 1)
%   source_pos   : source coordinates (N x 3), assumed to be in voxel indices
%   t2_mri       : FieldTrip MRI struct with .anatomy [Nx Ny Nz]
%
% Optional:
%   'slice_dim'      : 1,2,3 for x,y,z slicing (default 3)
%   'bilateral'      : mirror across X=0 (default false)
%   'display_unit'   : colorbar label
%   'flip_colormap'  : flip jet (default true)
%   'clim_low'       : lower color limit
%   'clim_high'      : upper color limit

% -------------------------
% Parse inputs
% -------------------------
p = inputParser;
addParameter(p,'slice_dim',3);
addParameter(p,'bilateral',false);
addParameter(p,'display_unit','');
addParameter(p,'flip_colormap',true);
addParameter(p,'clim_low',[]);
addParameter(p,'clim_high',[]);
parse(p,varargin{:});
opt = p.Results;

slice_dim = opt.slice_dim;
if ~ismember(slice_dim, [1 2 3])
    error('slice_dim must be 1, 2, or 3.');
end

% -------------------------
% Extract positions & values
% -------------------------
pos = source_pos;
vals = input_signal(:);

if opt.bilateral
    pos_right = pos;
    pos_right(:,1) = -pos(:,1);
    pos = [pos; pos_right];
    vals = [vals; vals];
end

% Assume these are voxel indices already; round to nearest voxel
x = round(pos(:,1));
y = round(pos(:,2));
z = round(pos(:,3));

% -------------------------
% MRI volume
% -------------------------
anat = t2_mri.anatomy;
if ndims(anat) == 4
    anat = anat(:,:,:,1);
end
[Nx, Ny, Nz] = size(anat);

% -------------------------
% Colour limits
% -------------------------
if ~isempty(opt.clim_low) && ~isempty(opt.clim_high)
    climits = [opt.clim_low; opt.clim_high];
elseif ~isempty(opt.clim_low)
    climits = [opt.clim_low; max(vals,[],'omitnan')];
else
    climits = [min(vals,[],'omitnan'); max(vals,[],'omitnan')];
end

% -------------------------
% Choose slices from source positions
% -------------------------
if slice_dim == 1
    coord_vec = x;
    dim_size = Nx;
elseif slice_dim == 2
    coord_vec = y;
    dim_size = Ny;
else
    coord_vec = z;
    dim_size = Nz;
end

levels_all = unique(coord_vec);
levels_all = levels_all(levels_all >= 1 & levels_all <= dim_size);

% Take a subset (e.g. 10–90% of sorted unique slices)
pct = 10:10:90;
if numel(levels_all) > 1
    idx_levels = round((pct/100)*(numel(levels_all)-1)) + 1;
else
    idx_levels = 1;
end
idx_levels = max(1, min(numel(levels_all), idx_levels));
slice_vals = levels_all(idx_levels);

nSlices = numel(slice_vals);
nCols = 3;
nRows = ceil(nSlices/nCols);

% -------------------------
% Figure
% -------------------------
figure('Color','w');
t = tiledlayout(nRows, nCols, 'TileSpacing','compact', 'Padding','compact');

for s = 1:nSlices
    k = slice_vals(s);  % slice index along slice_dim
    
    % Points on this slice
    if slice_dim == 1
        idx = (x == k);
        pts_in = [y(idx), z(idx)];  % plot Y vs Z
        img = squeeze(anat(k, :, :));  % [Ny Nz]
        img = rot90(img, -1);          % adjust orientation if needed
        xlabel_str = 'Y (vox)';
        ylabel_str = 'Z (vox)';
    elseif slice_dim == 2
        idx = (y == k);
        pts_in = [x(idx), z(idx)];  % plot X vs Z
        img = squeeze(anat(:, k, :));  % [Nx Nz]
        img = rot90(img, -1);
        xlabel_str = 'X (vox)';
        ylabel_str = 'Z (vox)';
    else  % slice_dim == 3
        idx = (z == k);
        pts_in = [x(idx), y(idx)];  % plot X vs Y
        img = squeeze(anat(:, :, k));  % [Nx Ny]
        % no rotation for axial, or adjust if your convention needs it
        xlabel_str = 'X (vox)';
        ylabel_str = 'Y (vox)';
    end
    
    v = vals(idx);
    if isempty(v)
        warning('No points at slice %d', k);
        continue
    end
    
    ax = nexttile;
    
    % Plot T2 slice
    imagesc(ax, img);
    colormap(ax, gray);
    caxis(ax, [prctile(double(img(:)), 2) prctile(double(img(:)), 98)]);
    axis(ax, 'image');
    hold(ax, 'on');
    
    % Overlay scatter in voxel/image coordinates
    % For axial: img is [Nx Ny], so column = X, row = Y
    % For sag/cor with rot90, orientation may need tweaking; adjust if off.
    scatter(ax, pts_in(:,1), pts_in(:,2), 60, v, 's', 'filled');
    
    clim(ax, climits);
    axis(ax, 'off');
    
    if slice_dim == 1
        title_txt = sprintf('x = %d', k);
    elseif slice_dim == 2
        title_txt = sprintf('y = %d', k);
    else
        title_txt = sprintf('z = %d', k);
    end
    title(ax, title_txt, 'FontSize', 16, 'FontWeight', 'bold');
end

% Global colormap for source values
if opt.flip_colormap
    colormap(flipud(jet));
else
    colormap(jet);
end

% Colorbar
ax_cb = axes('Position',[0 0 1 1], 'Visible','off');
if opt.flip_colormap
    colormap(ax_cb, flipud(jet));
else
    colormap(ax_cb, jet);
end
clim(ax_cb, climits);
cb = colorbar(ax_cb);
cb.Position = [0.94 0.2 0.01 0.6];
cb.FontSize = 14;
cb.FontName = 'Arial';
if ~isempty(opt.display_unit)
    cb.Label.String = opt.display_unit;
    cb.Label.FontSize = 16;
    cb.Label.FontWeight = 'bold';
end

end