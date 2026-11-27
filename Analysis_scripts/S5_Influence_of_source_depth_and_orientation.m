%% Analysis of influence of source depth and orientation on metric
%
% Depth analysis:
%   Cortex, cerebellum and subcortex
%
% Orientation analysis:
%   Cortex only
%
% Uses:
%   Loc_by_region.cortex / cerebellum / subcortex
%   metric_by_region.cortex / cerebellum / subcortex
%   Ori_by_region.cortex
%   inner_skull_mesh
%
% Assumptions:
%   Source positions and mesh coordinates are in metres.
%   Source orientations are N x 3 vectors.
%   Source locations, metric values and orientations share the same order.


% ------------------------------------------------------------------------ -
% 1) Prepare mesh
% -------------------------------------------------------------------------

V = double(inner_skull_mesh.pos);
F = double(inner_skull_mesh.tri);

FV = struct('faces', F, 'vertices', V);

% Face vertices
A = V(F(:,1),:);
B = V(F(:,2),:);
C = V(F(:,3),:);

% Face normals
Nf = cross(B-A, C-A, 2);
Nf = Nf ./ vecnorm(Nf,2,2);

% Face centroids
Fc = (A+B+C)/3;


% -------------------------------------------------------------------------
% 2) Define regions and plotting parameters
% -------------------------------------------------------------------------

region_names  = {'cortex', 'cerebellum', 'subcortex'};
region_labels = {'Cortex', 'Cerebellum', 'Subcortex'};

% Plasma colour scheme
cmap = plasma(256);

region_colors = [
    cmap(25,:)     % Cortex: purple
    cmap(125,:)    % Cerebellum: magenta
    cmap(220,:)    % Subcortex: orange/yellow
];

% Scatter opacity
region_alpha = [0.08 0.40 0.55];

fontSizeAxes = 28;
fontSizeAnnotations = 20;

% Grey halo
halo_color = [0.35 0.35 0.35];
halo_alpha = 0.30;

halo_blended = halo_alpha*halo_color + ...
              (1-halo_alpha)*[1 1 1];

halo_width  = 5.5;
trend_width = 3;


% -------------------------------------------------------------------------
% 3) Exclude cortical sources overlapping with other regions
% -------------------------------------------------------------------------

% Preserve original structures
Loc_filtered = Loc_by_region;
metric_filtered = metric_by_region;
Ori_filtered = Ori_by_region;

exclusion_distance_mm = 5;
exclusion_distance = exclusion_distance_mm/1000;

noncortical_pos = [
    Loc_filtered.cerebellum;
    Loc_filtered.subcortex
];

cortex_pos = Loc_filtered.cortex;

% Confirm alignment before filtering
assert(size(cortex_pos,1) == numel(metric_filtered.cortex), ...
    'Cortical locations and metric values do not match.');

assert(size(cortex_pos,1) == size(Ori_filtered.cortex,1), ...
    'Cortical locations and orientations do not match.');

assert(size(Ori_filtered.cortex,2) == 3, ...
    'Cortical source orientations must be N x 3.');

% Find nearest noncortical source
[~,dist_nearest] = knnsearch(noncortical_pos,cortex_pos);

keep_cortex = dist_nearest > exclusion_distance;

fprintf('\nCortical source exclusion:\n');
fprintf('Before:  %d\n',size(cortex_pos,1));
fprintf('Removed: %d\n',sum(~keep_cortex));
fprintf('Retained: %d\n',sum(keep_cortex));

% Apply identical filtering
Loc_filtered.cortex = Loc_filtered.cortex(keep_cortex,:);

metric_filtered.cortex = metric_filtered.cortex(keep_cortex);

Ori_filtered.cortex = Ori_filtered.cortex(keep_cortex,:);


% -------------------------------------------------------------------------
% 4) Calculate source depth for all regions
% -------------------------------------------------------------------------

metric_all       = [];
depth_all_mm  = [];
region_id_all = [];

depth_by_region = struct();
depth_ranges_mm = nan(numel(region_names),2);

for i = 1:numel(region_names)

    this_region = region_names{i};

    src_pos = double(Loc_filtered.(this_region));
    rdm = double(metric_filtered.(this_region));
    rdm = rdm(:);

    assert(size(src_pos,2) == 3, ...
        'Source positions must be N x 3.');

    assert(size(src_pos,1) == numel(rdm), ...
        'Location/metric mismatch for %s.',this_region);

    % Minimum Euclidean distance to inner-skull surface
    [dist_closest,~] = point2trimesh( ...
        FV,'QueryPoints',src_pos);

    depth_mm = abs(dist_closest(:))*1000;

    depth_by_region.(this_region) = depth_mm;

    valid_depth = depth_mm(isfinite(depth_mm));

    if ~isempty(valid_depth)
        depth_ranges_mm(i,:) = ...
            [min(valid_depth),max(valid_depth)];
    end

    % Pool results
    metric_all = [metric_all; rdm];

    depth_all_mm = [depth_all_mm; depth_mm];

    region_id_all = [
        region_id_all;
        repmat(i,numel(rdm),1)
    ];

end

% Remove invalid entries
valid = isfinite(depth_all_mm) & isfinite(metric_all);

depth_plot_mm = depth_all_mm(valid);
metric_plot      = metric_all(valid);
region_plot   = region_id_all(valid);

assert(~isempty(metric_plot),'No valid depth/metric observations.');


% -------------------------------------------------------------------------
% 5) Calculate cortical source orientation
% -------------------------------------------------------------------------

src_pos = double(Loc_filtered.cortex);
src_ori = double(Ori_filtered.cortex);

metric_cortex = double(metric_filtered.cortex);
metric_cortex = metric_cortex(:);

% Normalise source orientations
ori_norm = vecnorm(src_ori,2,2);

valid_ori = isfinite(ori_norm) & ori_norm > 0;

src_ori(valid_ori,:) = ...
    src_ori(valid_ori,:) ./ ori_norm(valid_ori);

% Find closest surface points
[~,pt_closest] = point2trimesh( ...
    FV,'QueryPoints',src_pos);

% Find nearest face centroid to each closest surface point
% This approximates the normal of the closest triangle.
face_idx = knnsearch(Fc,pt_closest);

% Corresponding surface normals
closest_normals = Nf(face_idx,:);

% Angle between orientation and surface normal
cos_theta = sum(src_ori .* closest_normals,2);

cos_theta = max(min(cos_theta,1),-1);

angle_deg = acosd(cos_theta);

% Fold angles from 0-180 degrees into 0-90 degrees
% 0 = radial, 90 = tangential
angle_deg_radial = min(angle_deg,180-angle_deg);

% Invalid orientations
angle_deg_radial(~valid_ori) = NaN;

% Select valid cortical metric and orientation values
valid_angle = isfinite(angle_deg_radial) & ...
              isfinite(metric_cortex);

angle_plot = angle_deg_radial(valid_angle);
metric_angle  = metric_cortex(valid_angle);


% -------------------------------------------------------------------------
% 6) Create orientation bins
% -------------------------------------------------------------------------

angle_edges = 0:15:90;

angle_bin = discretize(angle_plot,angle_edges);

angle_labels = arrayfun( ...
    @(a,b) sprintf('%d-%d',a,b), ...
    angle_edges(1:end-1), ...
    angle_edges(2:end), ...
    'UniformOutput',false);



%% -------------------------------------------------------------------------
% 7) Plot
% -------------------------------------------------------------------------

% Define metric-specific y-axis limits

switch lower(char(metric_type))

    case 'rdm'
        metric_ylim = [0 2];

    case 'mag'
        metric_ylim = [-100 100];

    case 'cc'
        metric_ylim = [0.5 1];

    case 're'
        metric_ylim = [0 100];

    case 'snr'
        metric_ylim = [];  % Automatic

    case 'snr_delta'
        metric_ylim = [];  % Automatic, including negative values

    case 'sensitivity'
        metric_ylim = [];  % Automatic

    case 'sensitivity_delta'
        metric_ylim = [];  % Automatic

    otherwise
        metric_ylim = [];  % Automatic

end

metric_label = upper(char(metric_type));

fig = figure('Color','w','Position',[100 100 1600 800]);

t = tiledlayout(fig,1,2, ...
    'TileSpacing','loose', ...
    'Padding','loose');
t.Units = 'normalized';
t.OuterPosition = [0.01 0.01 0.99 0.95];


% =========================================================================
% A) metric versus source depth
% =========================================================================

ax1 = nexttile(t,1);
hold(ax1,'on');

trend = struct();

% Reproducible subsampling for cortical scatter
rng(1);

cortex_display_fraction = 0.50;

% -------------------------------------------------------------------------
% A1) Scatter points and calculate region-specific trends
% -------------------------------------------------------------------------

for i = 1:numel(region_names)

    idx = region_plot == i;

    x = depth_plot_mm(idx);
    y = metric_plot(idx);

    trend(i).x = [];
    trend(i).mean = [];

    if isempty(x)
        continue;
    end

    % Display subset of cortex, all other sources
    if i == 1

        n_show = max(1, ...
            round(numel(x)*cortex_display_fraction));

        show_idx = randperm(numel(x),n_show);

    else

        show_idx = 1:numel(x);

    end

    scatter(ax1, ...
        x(show_idx), ...
        y(show_idx), ...
        12,region_colors(i,:), ...
        'filled', ...
        'MarkerFaceAlpha',region_alpha(i), ...
        'MarkerEdgeColor','none', ...
        'HandleVisibility','off');

    % Original moving-mean trend
    [x_sorted,order] = sort(x);

    y_sorted = y(order);

    window = max(5,round(numel(y_sorted)/30));
    window = min(window,numel(y_sorted));

    y_smooth = movmean(y_sorted,window);

    trend(i).x = x_sorted;
    trend(i).mean = y_smooth;

end


% -------------------------------------------------------------------------
% A2) Draw grey halos first
% -------------------------------------------------------------------------

for i = 1:numel(region_names)

    x = trend(i).x;
    y = trend(i).mean;

    if isempty(x)
        continue;
    end

    plot(ax1,x,y, ...
        'Color',halo_blended, ...
        'LineWidth',halo_width, ...
        'HandleVisibility','off');

end


% -------------------------------------------------------------------------
% A3) Draw coloured trends on top
% -------------------------------------------------------------------------

for i = 1:numel(region_names)

    x = trend(i).x;
    y = trend(i).mean;

    if isempty(x)
        continue;
    end

    plot(ax1,x,y, ...
        'Color',region_colors(i,:), ...
        'LineWidth',trend_width, ...
        'HandleVisibility','off');

end


% -------------------------------------------------------------------------
% A4) Region depth ranges inside the plot
% -------------------------------------------------------------------------

% Apply metric-specific limits before positioning bars
if ~isempty(metric_ylim)
    ylim(ax1, metric_ylim);
end

yl = ylim(ax1);
yr = diff(yl);

% Place bars near the upper y-axis limit
% Positions are relative to the full y-axis range
range_y = yl(2) - [0.035 0.105 0.175] * yr;

% Scale annotations with the y-axis range
cap_height   = 0.0125 * yr;
label_offset = 0.018 * yr;

for i = 1:numel(region_names)

    x1 = depth_ranges_mm(i,1);
    x2 = depth_ranges_mm(i,2);
    y  = range_y(i);

    if ~all(isfinite([x1 x2]))
        continue;
    end

    % Grey halo
    plot(ax1,[x1 x2],[y y], ...
        'Color',halo_blended, ...
        'LineWidth',7, ...
        'HandleVisibility','off');

    % Coloured range bar
    plot(ax1,[x1 x2],[y y], ...
        'Color',region_colors(i,:), ...
        'LineWidth',4, ...
        'HandleVisibility','off');

    % End caps
    plot(ax1,[x1 x1],[y-cap_height y+cap_height], ...
        'Color',[0.2 0.2 0.2], ...
        'LineWidth',1.5, ...
        'HandleVisibility','off');

    plot(ax1,[x2 x2],[y-cap_height y+cap_height], ...
        'Color',[0.2 0.2 0.2], ...
        'LineWidth',1.5, ...
        'HandleVisibility','off');

    % Labels
    text(ax1,(x1+x2)/2,y-label_offset, ...
        sprintf('%s (%.1f-%.1f mm)', ...
        region_labels{i},x1,x2), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontName','Arial', ...
        'FontSize',fontSizeAnnotations, ...
        'Color',[0.2 0.2 0.2]);
end

% -------------------------------------------------------------------------
% A5) Axis formatting - metric versus source depth
% -------------------------------------------------------------------------

xlabel(ax1, 'Source depth (mm)', ...
    'FontName','Arial');

ylabel(ax1, metric_label,'Interpreter','none','FontWeight','bold','FontName','Arial');
if strcmp(metric_label,'MAG')
    ylabel(ax1, 'MAG (%)','Interpreter','none','FontWeight','bold','FontName','Arial');
end

% Source depth limits
xlim(ax1, [floor(min(depth_plot_mm)/10)*10, ...
           ceil(max(depth_plot_mm)/10)*10]);

% Metric-specific Y limits
if ~isempty(metric_ylim)
    ylim(ax1, metric_ylim);
end

% Appearance
grid(ax1,'on');
box(ax1,'off');

set(ax1, ...
    'FontName','Arial', ...
    'FontSize',fontSizeAxes, ...
    'LineWidth',1, ...
    'TickDir','out', ...
    'Layer','top', ...
    'GridAlpha',0.10, ...
    'GridColor',[0.5 0.5 0.5]);

% =========================================================================
% B) metric versus cortical source orientation
% =========================================================================

ax2 = nexttile(t,2);
hold(ax2,'on');

% Include only populated bins
valid_bin = ~isnan(angle_bin);

% Boxplots for cortical sources
boxplot(ax2, ...
    metric_angle(valid_bin), ...
    angle_bin(valid_bin), ...
    'Positions',1:numel(angle_labels), ...
    'Labels',angle_labels, ...
    'Widths',0.60, ...
    'Symbol','', ...
    'Colors',region_colors(1,:));

% Colour the boxplot median lines
set(findobj(ax2,'Tag','Median'), ...
    'Color',[0.20 0.20 0.20], ...
    'LineWidth',2.5);

% Slightly thicker box and whisker lines
set(findobj(ax2,'Tag','Box'), ...
    'LineWidth',1.5);

set(findobj(ax2,'Tag','Whisker'), ...
    'LineWidth',1.5);

% Orientation axis
xlabel(ax2, ...
    'Source orientation (degrees; 0 = radial, 90 = tangential)');

ylabel(ax2, metric_label, 'Interpreter', 'none', 'FontWeight','bold');
if strcmp(metric_label,'MAG')
    ylabel(ax2, 'MAG (%)', 'Interpreter', 'none', 'FontWeight','bold');
end

xlim(ax2,[0.5 numel(angle_labels)+0.5]);

grid(ax2,'on');
box(ax2,'off');

set(ax2, ...
    'FontName','Arial', ...
    'FontSize',fontSizeAxes, ...
    'LineWidth',1, ...
    'TickDir','out', ...
    'Layer','top', ...
    'GridAlpha',0.10, ...
    'GridColor',[0.5 0.5 0.5]);

if ~isempty(metric_ylim)
    ylim(ax1,metric_ylim);
    ylim(ax2,metric_ylim);
end

% -------------------------------------------------------------------------
% Panel labels
% -------------------------------------------------------------------------

drawnow;

annotation(gcf,'textbox',[0.015 0.925 0.05 0.07], ...
    'String','A', ...
    'FontSize',40, ...
    'FontWeight','bold', ...
    'FontName','Arial', ...
    'EdgeColor','none', ...
    'Margin',0, ...
    'VerticalAlignment','middle', ...
    'FitBoxToText','on');

annotation(gcf,'textbox',[0.515 0.925 0.05 0.07], ...
    'String','B', ...
    'FontSize',40, ...
    'FontWeight','bold', ...
    'FontName','Arial', ...
    'EdgeColor','none', ...
    'Margin',0, ...
    'VerticalAlignment','middle', ...
    'FitBoxToText','on');

% -------------------------------------------------------------------------
% 8) Summary tables
% -------------------------------------------------------------------------

% Source depth ranges
depth_range_table = table( ...
    string(region_labels(:)), ...
    depth_ranges_mm(:,1), ...
    depth_ranges_mm(:,2), ...
    'VariableNames', ...
    {'Region','MinDepth_mm','MaxDepth_mm'});

disp('Source depth ranges:');
disp(depth_range_table);


% Cortical orientation summary
orientation_summary = table( ...
    string(angle_labels(:)), ...
    zeros(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    nan(numel(angle_labels),1), ...
    'VariableNames', ...
    {'AngleBin','N','Medianmetric','MADmetric', ...
     'Minmetric','P5metric','P90metric','P95metric','Maxmetric'});

for k = 1:numel(angle_labels)

    idx = angle_bin == k;

    values = metric_angle(idx);

    orientation_summary.N(k) = numel(values);

    if ~isempty(values)

        orientation_summary.Medianmetric(k) = median(values);
        orientation_summary.MADmetric(k) = mad(values,1);

        orientation_summary.Minmetric(k) = min(values);
        orientation_summary.P5metric(k) = prctile(values,5);
        orientation_summary.P90metric(k) = prctile(values,90);
        orientation_summary.P95metric(k) = prctile(values,95);
        orientation_summary.Maxmetric(k) = max(values);

    end
end

disp('Cortical source orientation analysis:');
disp(orientation_summary);

%% 9) Correlation analysis

% -------------------------------------------------------------------------
% A) Metric versus source depth (all regions)
% -------------------------------------------------------------------------

fprintf('\nCorrelation between %s and source depth:\n', ...
    upper(char(metric_type)));

for i = 1:numel(region_names)

    region = region_names{i};

    x = depth_by_region.(region);
    y = metric_filtered.(region);
    y = y(:);

    rho = corr(x,y, ...
        'Type','Spearman', ...
        'Rows','complete');

    fprintf('%s: Spearman rho = %.3f\n',region,rho);

end

% -------------------------------------------------------------------------
% B) Metric versus source orientation (cortex only)
% -------------------------------------------------------------------------

rho_orientation = corr(angle_plot(:),metric_angle(:), ...
    'Type','Spearman', ...
    'Rows','complete');

fprintf('\nCortical source orientation:\n');
fprintf('Metric vs orientation: Spearman rho = %.3f\n', ...
    rho_orientation);

% -------------------------------------------------------------------------
% C) Partial correlations controlling for depth and orientation
% -------------------------------------------------------------------------

depth_cortex = depth_by_region.cortex(:);
angle_cortex = angle_deg_radial(:);
metric_cortex = metric_cortex(:);

valid_joint = isfinite(depth_cortex) & ...
              isfinite(angle_cortex) & ...
              isfinite(metric_cortex);

d = depth_cortex(valid_joint);
a = angle_cortex(valid_joint);
m = metric_cortex(valid_joint);

% Correlation between depth and orientation
rho_depth_orientation = corr(d,a,'Type','Spearman');

% Orientation effect controlling for depth
rho_orientation_partial = partialcorr(m,a,d, ...
    'Type','Spearman');

% Depth effect controlling for orientation
rho_depth_partial = partialcorr(m,d,a, ...
    'Type','Spearman');

fprintf('\nCortical partial correlation analysis:\n');

fprintf('Depth vs orientation:                  rho = %.3f\n', ...
    rho_depth_orientation);

fprintf('Metric vs orientation (depth adjusted): rho = %.3f\n', ...
    rho_orientation_partial);

fprintf('Metric vs depth (orientation adjusted): rho = %.3f\n', ...
    rho_depth_partial);

%% 10) Analysis of high-RDM cortical sources

if strcmpi(char(metric_type),'rdm')

    threshold95 = prctile(m,95);

    high_rdm = m >= threshold95;

    fprintf('\nUpper-tail cortical RDM analysis:\n');

    fprintf('95th percentile RDM: %.3f\n',threshold95);

    fprintf('Median orientation, all sources: %.2f degrees\n', ...
        median(a));

    fprintf('Median orientation, high-RDM sources: %.2f degrees\n', ...
        median(a(high_rdm)));

    fprintf('Median depth, all sources: %.2f mm\n', ...
        median(d));

    fprintf('Median depth, high-RDM sources: %.2f mm\n', ...
        median(d(high_rdm)));

    fprintf('Radial sources (0-15 degrees), all sources: %.2f%%\n', ...
        100*mean(a <= 15));

    fprintf('Radial sources (0-15 degrees), high-RDM sources: %.2f%%\n', ...
        100*mean(a(high_rdm) <= 15));

end

%% Statistical test

regions = {'cortex','cerebellum','subcortex'};

for i = 1:numel(regions)
    region = regions{i};

    x = depth_by_region.(region);
    y = metric_filtered.(region);
    y = y(:);

    rho = corr(x,y, ...
        'Type','Spearman', ...
        'Rows','complete');

    fprintf('%s: Spearman rho = %.3f\n',region,rho);
end

%% Relationship between cortical source depth and orientation

figure('Color','w','Position',[100 100 800 650]);

scatter(d,a,10,'filled', ...
    'MarkerFaceColor',region_colors(1,:), ...
    'MarkerFaceAlpha',0.08, ...
    'MarkerEdgeColor','none');

hold on;

% Moving median trend
[d_sorted,idx] = sort(d);
a_sorted = a(idx);

window = round(numel(d_sorted)/30);

plot(d_sorted,movmedian(a_sorted,window), ...
    'Color',region_colors(1,:), ...
    'LineWidth',3);

xlabel('Source depth (mm)');
ylabel('Source orientation (degrees)');

ylim([0 90]);
yticks(0:15:90);

title(sprintf('Spearman \\rho = %.2f', ...
    rho_depth_orientation));

set(gca,'FontName','Arial', ...
    'FontSize',20, ...
    'TickDir','out');

grid on;
box off;