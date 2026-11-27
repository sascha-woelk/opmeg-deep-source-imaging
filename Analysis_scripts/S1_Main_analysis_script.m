%% Set up environment and load required packages

clearvars
close all
clc
restoredefaultpath
rehash toolboxcache

% choose toolbox
toolbox = 'ft'; % 'ft' or 'spm'

% define toolbox root directory
if ismac
    toolbox_folder = '/Applications/MATLAB_R2023b.app/toolbox';
elseif ispc
    toolbox_folder = fullfile(getenv('USERPROFILE'), 'Documents', 'MATLAB');
end

% define toolbox paths
spm_path         = fullfile(toolbox_folder, 'spm');
torso_tools_path = fullfile(toolbox_folder, 'torso_tools');
hbf_lc_path      = fullfile(toolbox_folder, 'hbf_lc_p');
iso2mesh_path    = fullfile(toolbox_folder, 'iso2mesh');
ft_path          = fullfile(toolbox_folder, 'fieldtrip');
gifti_path       = fullfile(toolbox_folder, 'gifti');
brewer_path      = fullfile(toolbox_folder, 'brewermap');
matplotlib_path  = fullfile(toolbox_folder, 'matplotlib');
mni2atlas_path = fullfile(toolbox_folder, 'mni2atlas');
nifti_path     = fullfile(toolbox_folder, 'nifti');

switch toolbox
    case 'spm'
        
        % init spm
        if isempty(which('spm'))
            addpath(spm_path)
            spm('defaults','eeg');
            spm_jobman('initcfg');
            fprintf('SPM environment loaded\n');
        end
        
        % create progress bar window
        spm('createintwin');
        
        % init hbf bem
        if isempty(which('hbf_SetPaths'))
            addpath(hbf_lc_path)
            
            hbf_SetPaths;
            
            % for FT compatibility install subfunctions to private folder for now
            fnames = {'hbf_LFM_B_LC_xyz', 'hbf_Phiinf_xyz', 'hbf_Binf_xyz'};
            exts = {'m','p'};
            dir_in = fullfile(hbf_lc_path, 'hbf_calc','private');
            dir_out = fullfile(torso_tools_path,'private');
            for ii = 1:numel(fnames)
                for jj = 1:numel(exts)
                    fin = spm_file(fnames{ii},'ext',exts{jj},'path',dir_in);
                    fout = spm_file(fin,'path',dir_out);
                    copyfile(fin,fout);
                end
            end
        end
        
        % init torso tools (and fieldtrip modifications)
        if isempty(which('tt_add_bem'))
            addpath(torso_tools_path)
        %     tt_add_bem;
        end
        
        % init iso2mesh
        if isempty(which('mesh2vol'))
            addpath(iso2mesh_path);
        end

    case 'ft'
        
        % init fieldtrip
        if isempty(which('ft_defaults'))
            addpath(ft_path)
            ft_defaults
        end
        
        % init gifti
        if isempty(which('gifti'))
            addpath(gifti_path)
        end

        % init iso2mesh
        if isempty(which('mesh2vol'))
            addpath(iso2mesh_path);
        end

        % init Helsinki BEM framework
        if isempty(which('hbf_SetPaths'))
            addpath(hbf_lc_path)
            hbf_SetPaths;
        end

        % init brewermap
        if isempty(which('brewermap'))
            addpath(brewer_path)
            addpath(matplotlib_path)
        end

        % init mni2atlas
        if isempty(which('mni2atlas'))
            addpath(mni2atlas_path)
        end

        % init nifti
        if isempty(which('load_nii'))
            addpath(nifti_path)
        end

end

%% Define directories

if ispc
    cloudRoot = fullfile(getenv('USERPROFILE'), ...
        'OneDrive - University College London');
elseif ismac
    cloudRoot = fullfile(getenv('HOME'), ...
        'Library', 'CloudStorage', ...
        'OneDrive-UniversityCollegeLondon');
end

workingDir = fullfile(cloudRoot, 'OPM subcortical');
nyheadDir  = fullfile(workingDir, 'NY_Head');
femDir     = fullfile(workingDir, 'FEM');
bemDir     = fullfile(workingDir, 'BEM');
atlasDir   = fullfile(workingDir, 'Atlases');

cd(workingDir)

% custom functions
addpath(fullfile(workingDir,'Functions'))

%% Load head model

% target surface mesh properties
target_face_count = 10000;

doSmooth = false;
nSmooth  = 3;
alphaSM  = 0.2;

% ---------- scalp ----------
raw = ft_read_headshape(fullfile(bemDir, 'scalp_orig_surface.stl'), 'unit', 'mm');
V = double(raw.pos);
F = double(raw.tri);
orig_face_count = target_face_count / size(F,1);

[V,F] = meshcheckrepair(V,F,'dup');
[V,F] = meshcheckrepair(V,F,'deep');
[V,F] = meshresample(V,F,orig_face_count);     % or remeshsurf(V,F,orig_face_count)

if doSmooth
    [conn,~] = meshconn(F,size(V,1));
    mask = zeros(size(V,1),1);            % smooth all nodes
    V = smoothsurf(V,mask,conn,nSmooth,alphaSM);
end

scalp_mesh = [];
scalp_mesh.pos  = V;
scalp_mesh.tri  = F;
scalp_mesh.unit = 'mm';
scalp_mesh = ft_convert_units(scalp_mesh,'m');

% ---------- outer skull ----------
raw = ft_read_headshape(fullfile(bemDir, 'outer_skull_orig_surface.stl'), 'unit', 'mm');
V = double(raw.pos);
F = double(raw.tri);
orig_face_count = target_face_count / size(F,1);

[V,F] = meshcheckrepair(V,F,'dup');
[V,F] = meshcheckrepair(V,F,'deep');
[V,F] = meshresample(V,F,orig_face_count);

if doSmooth
    [conn,~] = meshconn(F,size(V,1));
    mask = zeros(size(V,1),1);
    V = smoothsurf(V,mask,conn,nSmooth,alphaSM);
end

outer_skull_mesh = [];
outer_skull_mesh.pos  = V;
outer_skull_mesh.tri  = F;
outer_skull_mesh.unit = 'mm';
outer_skull_mesh = ft_convert_units(outer_skull_mesh,'m');

% ---------- inner skull ----------
raw = ft_read_headshape(fullfile(bemDir, 'inner_skull_orig_surface.stl'), 'unit', 'mm');
V = double(raw.pos);
F = double(raw.tri);
orig_face_count = target_face_count / size(F,1);

[V,F] = meshcheckrepair(V,F,'dup');
[V,F] = meshcheckrepair(V,F,'deep');
[V,F] = meshresample(V,F,orig_face_count);

if doSmooth
    [conn,~] = meshconn(F,size(V,1));
    mask = zeros(size(V,1),1);
    V = smoothsurf(V,mask,conn,nSmooth,alphaSM);
end

inner_skull_mesh = [];
inner_skull_mesh.pos  = V;
inner_skull_mesh.tri  = F;
inner_skull_mesh.unit = 'mm';
inner_skull_mesh = ft_convert_units(inner_skull_mesh,'m');

% Confirm final meshes (Stenroos et al. (2014) employed 2500 vertices each
fprintf('Inner skull vertices: %d\n', size(inner_skull_mesh.tri,1));
fprintf('Outer skull vertices: %d\n', size(outer_skull_mesh.tri,1));
fprintf('Scalp vertices: %d\n',       size(scalp_mesh.tri,1));

%% Load grad structure

load(fullfile(nyheadDir, 'grad_full.mat'))
grad = ft_convert_units(grad, 'm');

pos_unique = unique(grad.chanpos, 'rows', 'stable');

D = pdist(pos_unique);
meanDist = mean(D);
sdDist   = std(D);


pos_unique = unique(grad.chanpos, 'rows', 'stable') * 1000;
[~, D] = knnsearch(pos_unique, pos_unique, 'K', 2);
D_nearest = D(:,2);

meanDist = mean(D_nearest);
sdDist   = std(D_nearest);

fprintf('Unique sensor positions: %d\n', size(pos_unique,1));
fprintf('Mean pairwise distance: %.2f mm\n', meanDist);
fprintf('SD pairwise distance: %.2f mm\n', sdDist);

%% Load source model

% Read dipoles
inputDir   = fullfile(femDir, 'duneuro_inputs');
dip = readmatrix(fullfile(inputDir, ...
    'dipoles_whole_brain.txt'));

dippos = dip(:,1:3);
dipori = dip(:,4:6);

sourcemodel         = [];
sourcemodel.pos     = dippos;
sourcemodel.ori     = dipori;
sourcemodel.inside  = ones(size(dippos, 1), 1);
sourcemodel.unit    = 'mm';
sourcemodel = ft_convert_units(sourcemodel, 'm');

cfg = [];
cfg.method = 'singleshell';
headmodel_val = ft_prepare_headmodel(cfg, inner_skull_mesh);

inside = ft_inside_headmodel(sourcemodel.pos, headmodel_val);

n_inside = sum(inside);
n_total  = numel(inside);
pct_inside = 100 * n_inside / n_total;

fprintf('Sources inside inner skull boundary: %d / %d (%.2f%%)\n', n_inside, n_total, pct_inside);

%% Plot full model

figure; hold on;

% Three compartment meshes for BEM
patch('Vertices', inner_skull_mesh.pos, ...
      'Faces', inner_skull_mesh.tri, ...
      'FaceColor', 'red', ...
      'FaceAlpha', 0.25, ...
      'EdgeColor', 'none');

patch('Vertices', outer_skull_mesh.pos, ...
      'Faces', outer_skull_mesh.tri, ...
      'FaceColor', 'blue', ...
      'FaceAlpha', 0.18, ...
      'EdgeColor', 'none');


% NY Head scalp surface cleaned (via Blender)
patch('Vertices', scalp_mesh.pos, ...
      'Faces', scalp_mesh.tri, ...
      'FaceAlpha', 0.25, ...
      'EdgeColor', 'none');

% Sensor array
ft_plot_sens(grad, 'coilshape', 'circle', 'coil', true, 'orientation', true)

% Sources
arrow_scale = 0.002; % metres
dot_size    = 0.008;
dipoleColor = 'black';
scatter3( ...
    sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    dot_size, dipoleColor, 'filled', ...
    'MarkerFaceAlpha', 0.55, ...
    'MarkerEdgeAlpha', 0.25);
quiver3( ...
    sourcemodel.pos(:,1), ...
    sourcemodel.pos(:,2), ...
    sourcemodel.pos(:,3), ...
    arrow_scale * sourcemodel.ori(:,1), ...
    arrow_scale * sourcemodel.ori(:,2), ...
    arrow_scale * sourcemodel.ori(:,3), ...
    0, ...
    'Color', dipoleColor, ...
    'LineWidth', 0.8, ...
    'MaxHeadSize', 0.8);

axis equal
axis off
view(-90,0)
axis vis3d
camlight
lighting gouraud

legend({'Inner skull','Outer skull','Scalp'});

%% Correction of source locations - Step 1: setup

maxIter   = 20; % number of interations to correct source locations
step_gain = 1; % multiple of the min distance to shift the sources inward

V = inner_skull_mesh.pos;
F = inner_skull_mesh.tri;
FV = struct('vertices', V, 'faces', F);   % for point2trimesh

% Face normals + centroids (kept for optional visualization or later use)
A  = V(F(:,1),:);
B  = V(F(:,2),:);
C  = V(F(:,3),:);
Nf = cross(B-A, C-A, 2);
Nf = Nf ./ vecnorm(Nf,2,2);
Fc = (A+B+C)/3;

%% Correction of source locations - Step 2: at least 2 mm from inner skull

% min_depth = 0.002; % 2 mm
% 
% source_pos_orig = double(sourcemodel.pos);
% source_pos_corr1 = source_pos_orig;
% Nsrc = size(source_pos_corr1,1);
% 
% pos_hist = nan(Nsrc, 3, maxIter+1);
% pos_hist(:,:,1) = source_pos_corr1;
% 
% need_fix = true(Nsrc,1);
% 
% for it = 1:maxIter
%     idx = find(need_fix);
%     if isempty(idx)
%         break
%     end
% 
%     [~, closest_pts] = point2trimesh(FV, 'QueryPoints', source_pos_corr1(idx,:));
%     v = source_pos_corr1(idx,:) - closest_pts;
%     d = vecnorm(v, 2, 2);
% 
%     good = d > eps;
%     u = zeros(size(v));
%     u(good,:) = v(good,:) ./ d(good,:);
% 
%     fix_now = d < min_depth;
%     fprintf('Iter %d: need_fix=%d\n', it, nnz(fix_now));
% 
%     if any(fix_now)
%         % source_pos_corr1(idx(fix_now),:) = closest_pts(fix_now,:) + min_depth * u(fix_now,:);
%         source_pos_corr1(idx(fix_now),:) = closest_pts(fix_now,:) + (step_gain * min_depth) * u(fix_now,:);
%     end
% 
%     pos_hist(:,:,it+1) = source_pos_corr1;
% 
%     need_fix = false(Nsrc,1);
%     need_fix(idx) = fix_now;
% end
% 
% % Print shift statistics based on 2 mm minimum distance
% shift_amount = vecnorm(source_pos_corr1 - source_pos_orig, 2, 2) * 1000;  % mm
% N_shifted = sum(shift_amount > 0.01);  % >0.01 mm threshold
% fprintf('Number of sources shifted: %d / %d (%.1f%%)\n', N_shifted, Nsrc, 100*N_shifted/Nsrc);
% 
% shifted = shift_amount > 0;
% if N_shifted > 0
%     avg_shift = mean(shift_amount(shifted));
%     sd_shift  = std(shift_amount(shifted));
%     fprintf('Average shift: %.2f mm (SD: %.2f mm)\n', avg_shift, sd_shift);
% else
%     fprintf('No sources needed shifting\n');
% end
% 
% %% Plotting Step 2 (ONLY corrected sources)
% idx_plot = shifted;
% figure; hold on; axis equal; view(3); grid on;
% 
% % optional: plot skull surface
% ft_plot_mesh(inner_skull_mesh, ...
%     'facecolor','pink', ...
%     'edgecolor','none', ...
%     'facealpha',0.25);
% 
% % valid history length
% T = size(pos_hist,3);
% validFrame = false(1,T);
% for t = 1:T
%     validFrame(t) = any(isfinite(pos_hist(:,1,t)));
% end
% Tuse = find(validFrame, 1, 'last');
% if isempty(Tuse)
%     Tuse = 1;
% end
% 
% idx_shifted = find(idx_plot);
% 
% % trajectories
% for k = 1:numel(idx_shifted)
%     i = idx_shifted(k);
%     Xi = squeeze(pos_hist(i,1,1:Tuse)).';
%     Yi = squeeze(pos_hist(i,2,1:Tuse)).';
%     Zi = squeeze(pos_hist(i,3,1:Tuse)).';
%     good = isfinite(Xi) & isfinite(Yi) & isfinite(Zi);
%     Xi = Xi(good);
%     Yi = Yi(good);
%     Zi = Zi(good);
% 
%     if numel(Xi) >= 2
%         plot3(Xi, Yi, Zi, '-', 'Color', [0 0 0], 'LineWidth', 1);
%         plot3(Xi, Yi, Zi, '.', 'Color', [0 0 0], 'MarkerSize', 8);
%     end
% end
% 
% % start & final positions
% scatter3(source_pos_orig(idx_plot,1), ...
%          source_pos_orig(idx_plot,2), ...
%          source_pos_orig(idx_plot,3), ...
%          5, 'filled', ...
%          'MarkerFaceColor', [0.2 0.2 0.2]);
% 
% scatter3(source_pos_corr1(idx_plot,1), ...
%          source_pos_corr1(idx_plot,2), ...
%          source_pos_corr1(idx_plot,3), ...
%          15, 'filled', ...
%          'MarkerFaceColor', [0 0.45 0.74]);
% 
% title(sprintf('Corrected sources only (N=%d)', nnz(idx_plot)));
% hold off;

%% Correction of source locations - Step 3: Calculate triangle side lengths
e1 = [F(:,1) F(:,2)];
e2 = [F(:,2) F(:,3)];
e3 = [F(:,3) F(:,1)];
E = [e1; e2; e3];
E = sort(E,2);
E = unique(E,"rows");

p1 = V(E(:,1), :);
p2 = V(E(:,2), :);
edge_len = vecnorm(p1 - p2, 2, 2);
max_edge_len = max(edge_len);
mean_edge_len = mean(edge_len);

fprintf('Inner skull edges: N = %d\n', numel(edge_len));
fprintf('  min  = %.3f mm\n', 1e3*min(edge_len));
fprintf('  max  = %.3f mm\n', 1e3*max(edge_len));
fprintf('  mean = %.3f mm\n', 1e3*mean(edge_len));
fprintf('  median = %.3f mm\n', 1e3*median(edge_len));

figure;
histogram(1e3*edge_len, 50);
xlabel('Triangle side length (mm)');
ylabel('Count');
title('Inner skull mesh TSL');

%% Correction of source locations - Step 4: Ensure 0.5 TSL distance

source_pos_orig = double(sourcemodel.pos);
source_pos_corr1 = source_pos_orig;
source_pos_corr2 = source_pos_orig;
% source_pos_corr2 = source_pos_corr1;

min_depth2 = mean_edge_len * 0.5;
Nsrc = size(source_pos_corr2,1);

pos_hist2 = nan(Nsrc, 3, maxIter+1);
pos_hist2(:,:,1) = source_pos_corr2;

need_fix = true(Nsrc,1);

for it = 1:maxIter
    idx = find(need_fix);
    if isempty(idx)
        break
    end

    [~, closest_pts] = point2trimesh(FV, 'QueryPoints', source_pos_corr2(idx,:));
    v = source_pos_corr2(idx,:) - closest_pts;
    d = vecnorm(v, 2, 2);

    good = d > eps;
    u = zeros(size(v));
    u(good,:) = v(good,:) ./ d(good,:);

    fix_now = d < min_depth2;
    fprintf('Iter %d: shallow=%d\n', it, nnz(fix_now));

    if any(fix_now)
        source_pos_corr2(idx(fix_now),:) = closest_pts(fix_now,:) + (step_gain * min_depth2) * u(fix_now,:);
    end

    pos_hist2(:,:,it+1) = source_pos_corr2;

    need_fix = false(Nsrc,1);
    need_fix(idx) = fix_now;
end

% Shift statistics (Step 4)
shift_amount2 = vecnorm(source_pos_corr2 - source_pos_corr1, 2, 2) * 1000;
N_shifted2 = sum(shift_amount2 > 0.00001);
fprintf('Number of sources shifted (Step 4): %d / %d (%.1f%%)\n', ...
    N_shifted2, Nsrc, 100*N_shifted2/Nsrc);

shifted2 = shift_amount2 > 0;

if N_shifted2 > 0
    avg_shift = mean(shift_amount2(shifted2));
    sd_shift  = std(shift_amount2(shifted2));
    fprintf('Average shift: %.2f mm (SD: %.2f mm)\n', avg_shift, sd_shift);
else
    fprintf('No sources needed shifting\n');
end

%% Confirm all sources are still within the inner skull volume

inside = ft_inside_headmodel(source_pos_corr2, headmodel_val);

n_inside = sum(inside);
n_total  = numel(inside);
pct_inside = 100 * n_inside / n_total;

fprintf('Sources inside inner skull boundary: %d / %d (%.2f%%)\n', n_inside, n_total, pct_inside);

%% Plotting Step 4 (ONLY corrected sources)
idx_plot2 = shifted2;
figure; hold on; axis equal; view(3); grid on;

ft_plot_mesh(inner_skull_mesh, ...
    'facecolor','pink', ...
    'edgecolor','none', ...
    'facealpha',0.25);

T2 = size(pos_hist2,3);
validFrame2 = false(1,T2);
for t = 1:T2
    validFrame2(t) = any(isfinite(pos_hist2(:,1,t)));
end
Tuse2 = find(validFrame2, 1, 'last');
if isempty(Tuse2)
    Tuse2 = 1;
end

idx_shifted2 = find(idx_plot2);

for k = 1:numel(idx_shifted2)
    i = idx_shifted2(k);
    Xi = squeeze(pos_hist2(i,1,1:Tuse2)).';
    Yi = squeeze(pos_hist2(i,2,1:Tuse2)).';
    Zi = squeeze(pos_hist2(i,3,1:Tuse2)).';
    good = isfinite(Xi) & isfinite(Yi) & isfinite(Zi);
    Xi = Xi(good);
    Yi = Yi(good);
    Zi = Zi(good);

    if numel(Xi) >= 2
        plot3(Xi, Yi, Zi, '-', 'Color', [0 0 0], 'LineWidth', 1);
        plot3(Xi, Yi, Zi, '.', 'Color', [0 0 0], 'MarkerSize', 8);
    end
end

% scatter3(source_pos_corr1(idx_plot2,1), ...
%          source_pos_corr1(idx_plot2,2), ...
%          source_pos_corr1(idx_plot2,3), ...
%          15, 'filled', ...
%          'MarkerFaceColor', [0.2 0.2 0.2]);

scatter3(source_pos_corr2(idx_plot2,1), ...
         source_pos_corr2(idx_plot2,2), ...
         source_pos_corr2(idx_plot2,3), ...
         18, 'filled', ...
         'MarkerFaceColor', [0 0.45 0.74]);

title(sprintf('Step 4 corrected sources only (N=%d)', nnz(idx_plot2)));
view(-90,0);
hold off;

%% Wrap the final sources in a structure
all_sources = struct();
all_sources.pos    = source_pos_corr2;
all_sources.inside = ones(size(sourcemodel.pos, 1), 1);
all_sources.unit   = 'm';

%% Nolte Single Shell - Prepare volume conduction model

% Prepare the volume-conduction model (using only the brain surface)
cfg                     = [];
cfg.method              = 'singleshell';
vol_head_ncs            = ft_prepare_headmodel(cfg, inner_skull_mesh);

% Confirm sources are all within the head model
inside = ft_inside_headmodel(sourcemodel.pos, vol_head_ncs);
fprintf('Number of sources outside the headmodel: %d\n', sum(~inside));

% Compute forward model
cfg                     = [];
cfg.sourcemodel         = all_sources;
cfg.headmodel           = vol_head_ncs;
cfg.grad                = grad;
cfg.channel             = grad.label;
cfg.reducerank          = 'no';
% cfg.backproject         = 'yes';
fwd = ft_prepare_leadfield(cfg);

% Compute predicted sensor values per source (unit strength dipole)
for i = 1:length(fwd.leadfield)
  if ~isempty(fwd.leadfield{i})
    sensor_values_nolte(:, i) = fwd.leadfield{i} * sourcemodel.ori(i,:)';
  end
end

%% Plot NCS volume

figure; hold on;

% Three compartment meshes for BEM
patch('Vertices', vol_head_ncs.bnd.pos, ...
      'Faces', vol_head_ncs.bnd.tri, ...
      'FaceColor', 'red', ...
      'FaceAlpha', 0.25, ...
      'EdgeColor', 'none');

%% Boundary Element Method

%%% Set up meshes for volume conduction model

% Inner skull first
clear bnd
bnd(1) = inner_skull_mesh;

% Outer skull next
bnd(2) = outer_skull_mesh;

% Scalp last
bnd(3) = scalp_mesh;

% Check mesh triangle orientation (should be 1 = CCW)
for i = 1:3
    hbf_CheckTriangleOrientation(bnd(i).pos, bnd(i).tri)
end

cfg        = [];
cfg.method = 'hbf';
cfg.checkmesh = 1;
switch cfg.method
    case 'openmeeg'
        setenv('PATH', ['C:\Program Files\OpenMEEG\bin;' getenv('PATH')]);
        cfg.conductivity = [0.33 0.008 0.43]; % Piastra et al. (2018)
    case 'hbf'
        ci = [0.33 0.008 0.43]; % Piastra et al. (2018)
        % ci = [0.33 0.33/51 0.33]; % Stenroos et al. (2014)
        co = [ci(2:3) 0];  % remember, meshes are ordered in -> out
        cfg.conductivity = [ci;co];
end
headmodel  = ft_prepare_headmodel(cfg, bnd);

% Compute forward model
cfg                     = [];
cfg.sourcemodel         = all_sources;
cfg.headmodel           = headmodel;
cfg.grad                = grad;
cfg.reducerank          = 'no';
% cfg.backproject         = 'yes';
fwd = ft_prepare_leadfield(cfg);

% Compute predicted sensor values per source (unit strength dipole)
for i = 1:length(fwd.leadfield)
  if ~isempty(fwd.leadfield{i})
    sensor_values_bem(:, i) = fwd.leadfield{i} * sourcemodel.ori(i,:)';
  end
end

%% Finite Element Method

% Load preprocessed FEM leadfields from DUNeuro
load(fullfile(femDir,'fem_outputs_venant_whole_brain.mat'))

% Extract only the leadfields in matrix form (sensors x sources)
sensor_values_fem = cell2mat(fem_leadfields.leadfield');

%% Load cortical surface mesh for visualization

scirun_file = fullfile(nyheadDir, 'visualization', 'lh_central.mat');
cortical_surfaces = load(scirun_file);

cortex_surface = [];
cortex_surface.pos = cortical_surfaces.lh_central_scirun.node;
cortex_surface.tri = cortical_surfaces.lh_central_scirun.tri;
cortex_surface.unit = 'mm';
cortex_surface = ft_convert_units(cortex_surface, 'm');

%% Load inflated cortical surface mesh for visualization

scirun_file = fullfile(nyheadDir, 'visualization', 'lh_central_inflate_2.mat');
inflated_cortical_surfaces = load(scirun_file);

cortex_surface_inflated = [];
cortex_surface_inflated.pos = inflated_cortical_surfaces.scirun.node;
cortex_surface_inflated.tri = inflated_cortical_surfaces.scirun.face;
cortex_surface_inflated.unit = 'mm';
cortex_surface_inflated = ft_convert_units(cortex_surface_inflated, 'm');

%% Load subcortical surface mesh for visualization

raw = ft_read_headshape(fullfile(nyheadDir, 'visualization', 'model_subcortical_simnibs_flipped.stl'), 'unit', 'mm');

subcortex_surface = [];
subcortex_surface.pos  = raw.pos;
subcortex_surface.tri  = raw.tri;
subcortex_surface.unit = 'mm';
subcortex_surface = ft_convert_units(subcortex_surface,'m');

%% Define source region masks

tol = 1e-6;   % adjust if necessary

% Cortex first
load(fullfile(nyheadDir, 'source_space_lh_central_35k.mat'))
sources_cortex_pos = double(lh_central_35k_moved ./ 1000);
% Keep only left hemisphere
keep = sources_cortex_pos(:,1) <= 0;
sources_cortex_pos = sources_cortex_pos(keep,:);
% Create the mask
A = sources_cortex_pos;
B = sourcemodel.pos;
[cortex_mask, idx] = ismembertol(B, A, tol, 'ByRows', true);

% Subcortex next
load(fullfile(nyheadDir,"sources_db","sources_db_3_valid.mat"))
sources_subcortex_pos = double(sources_db_3.node ./ 1000);
% Keep only left hemisphere
keep = sources_subcortex_pos(:,1) <= 0;
sources_subcortex_pos = sources_subcortex_pos(keep,:);
% Create the mask;
A               = sources_subcortex_pos;
subcortex_mask  = ismembertol(B, A, tol, 'ByRows', true);

% Cerebellum last
load(fullfile(nyheadDir,"sources_cb","sources_cb_3_valid.mat"))
sources_cerebellum_pos = double(sources_cb_3.node ./ 1000);
% Keep only left hemisphere
keep = sources_cerebellum_pos(:,1) <= 0;
sources_cerebellum_pos = sources_cerebellum_pos(keep,:);
% Create the mask;
A               = sources_cerebellum_pos;
cerebellum_mask  = ismembertol(B, A, tol, 'ByRows', true);

fprintf('Cortex: %d  Subcortex: %d  Cerebellum: %d\n', ...
    sum(cortex_mask), sum(subcortex_mask), sum(cerebellum_mask));

% Consistency check
label_sum = cortex_mask + subcortex_mask + cerebellum_mask;
n_exactly_one = sum(label_sum == 1);
n_none        = sum(label_sum == 0);
n_multi       = sum(label_sum > 1);
fprintf('\n=== SOURCE CLASSIFICATION SUMMARY ===\n');
fprintf('Total sources        : %d\n', size(B,1));
fprintf('Exactly 1 label      : %d\n', n_exactly_one);
fprintf('Unassigned (0 labels): %d\n', n_none);
fprintf('Multi-assigned (>1)  : %d\n', n_multi);

%% Map subcortical X/Y/Z orientations using subcortical_mask

src_pos = double(sourcemodel.pos);
src_ori = double(sourcemodel.ori);

% unique subcortical positions
sub_pos_all = src_pos(subcortex_mask, :);
sub_idx_all = find(subcortex_mask);

% unique locations (each appears 3 times)
[subcortex_pos_unique, ~, loc_id] = unique(sub_pos_all, 'rows');
nLoc = size(subcortex_pos_unique, 1);

idx_x = zeros(nLoc, 1);
idx_y = zeros(nLoc, 1);
idx_z = zeros(nLoc, 1);

for i = 1:nLoc
    hits_local = find(loc_id == i);   % indices within subcortex subset
    hits_global = sub_idx_all(hits_local);   % indices in full sourcemodel

    assert(numel(hits_global) == 3, ...
        'Location %d: expected 3 orientations, found %d', i, numel(hits_global));

    for h = 1:numel(hits_global)
        ori = src_ori(hits_global(h), :);
        if     ori(1) == 1, idx_x(i) = hits_global(h);
        elseif ori(2) == 1, idx_y(i) = hits_global(h);
        elseif ori(3) == 1, idx_z(i) = hits_global(h);
        else
            error('Location %d: unexpected orientation [%.1f %.1f %.1f]', ...
                i, ori(1), ori(2), ori(3));
        end
    end
end

assert(all(idx_x > 0) && all(idx_y > 0) && all(idx_z > 0), ...
    'Some orientations not matched');

fprintf('Subcortex: %d unique locations x 3 orientations\n', nLoc);

% Build intermediate results matrices
sv_nolte_sub = cat(3, sensor_values_nolte(:, idx_x), ...
                      sensor_values_nolte(:, idx_y), ...
                      sensor_values_nolte(:, idx_z));

sv_bem_sub   = cat(3, sensor_values_bem(:,   idx_x), ...
                      sensor_values_bem(:,   idx_y), ...
                      sensor_values_bem(:,   idx_z));

sv_fem_sub   = cat(3, sensor_values_fem(:,   idx_x), ...
                      sensor_values_fem(:,   idx_y), ...
                      sensor_values_fem(:,   idx_z));

fprintf('sv_fem_sub: %d channels x %d locations x 3 orientations\n', ...
    size(sv_fem_sub,1), nLoc);

%% Subcortical SVD decomposition: find radial and tangential directions per source

nChan_bem_sub   = size(sv_bem_sub,   1);
nChan_nolte_sub = size(sv_nolte_sub, 1);
nChan_fem_sub   = size(sv_fem_sub,   1);

% preallocate: nChan x nLoc for each component
sv_bem_sub_tan1   = zeros(nChan_bem_sub,   nLoc);
sv_bem_sub_tan2   = zeros(nChan_bem_sub,   nLoc);
sv_bem_sub_rad    = zeros(nChan_bem_sub,   nLoc);

sv_nolte_sub_tan1 = zeros(nChan_nolte_sub, nLoc);
sv_nolte_sub_tan2 = zeros(nChan_nolte_sub, nLoc);
sv_nolte_sub_rad  = zeros(nChan_nolte_sub, nLoc);

sv_fem_sub_tan1   = zeros(nChan_fem_sub,   nLoc);
sv_fem_sub_tan2   = zeros(nChan_fem_sub,   nLoc);
sv_fem_sub_rad    = zeros(nChan_fem_sub,   nLoc);

for i = 1:nLoc
    % assemble nChan x 3 ori leadfield for this location
    L_bem_sub   = squeeze(sv_bem_sub(:,   i, :));
    L_nolte_sub = squeeze(sv_nolte_sub(:, i, :));
    L_fem_sub   = squeeze(sv_fem_sub(:,   i, :));

    % SVD: L = U*S*V'
    % U(:,1), U(:,2) -> tangential sensor patterns (large singular values)
    % U(:,3)         -> radial sensor pattern      (small singular value)
    [U, S, ~] = svd(L_bem_sub,   'econ');
    sv_bem_sub_tan1(:,i) = U(:,1) * S(1,1);
    sv_bem_sub_tan2(:,i) = U(:,2) * S(2,2);
    sv_bem_sub_rad(:,i)  = U(:,3) * S(3,3);

    [U, S, ~] = svd(L_nolte_sub, 'econ');
    sv_nolte_sub_tan1(:,i) = U(:,1) * S(1,1);
    sv_nolte_sub_tan2(:,i) = U(:,2) * S(2,2);
    sv_nolte_sub_rad(:,i)  = U(:,3) * S(3,3);

    [U, S, ~] = svd(L_fem_sub,   'econ');
    sv_fem_sub_tan1(:,i) = U(:,1) * S(1,1);
    sv_fem_sub_tan2(:,i) = U(:,2) * S(2,2);
    sv_fem_sub_rad(:,i)  = U(:,3) * S(3,3);
end

fprintf('SVD done: %d locations\n', nLoc);
fprintf('Mean singular values — Nolte: tan1=%.2e  tan2=%.2e  rad=%.2e\n', ...
    mean(vecnorm(sv_nolte_sub_tan1)), mean(vecnorm(sv_nolte_sub_tan2)), mean(vecnorm(sv_nolte_sub_rad)));
fprintf('Mean singular values — BEM:   tan1=%.2e  tan2=%.2e  rad=%.2e\n', ...
    mean(vecnorm(sv_bem_sub_tan1)),   mean(vecnorm(sv_bem_sub_tan2)),   mean(vecnorm(sv_bem_sub_rad)));
fprintf('Mean singular values — FEM:   tan1=%.2e  tan2=%.2e  rad=%.2e\n', ...
    mean(vecnorm(sv_fem_sub_tan1)),   mean(vecnorm(sv_fem_sub_tan2)),   mean(vecnorm(sv_fem_sub_rad)));

%% Map cerebellar X/Y/Z orientations using cerebellum_mask

cereb_pos_all = src_pos(cerebellum_mask, :);
cereb_idx_all = find(cerebellum_mask);

[cerebellum_pos_unique, ~, loc_id] = unique(cereb_pos_all, 'rows');
nLoc_cereb = size(cerebellum_pos_unique, 1);

idx_x_c = zeros(nLoc_cereb, 1);
idx_y_c = zeros(nLoc_cereb, 1);
idx_z_c = zeros(nLoc_cereb, 1);

for i = 1:nLoc_cereb
    hits_local  = find(loc_id == i);
    hits_global = cereb_idx_all(hits_local);

    assert(numel(hits_global) == 3, ...
        'Cerebellum location %d: expected 3 orientations, found %d', i, numel(hits_global));

    for h = 1:numel(hits_global)
        ori = src_ori(hits_global(h), :);
        if     ori(1) == 1, idx_x_c(i) = hits_global(h);
        elseif ori(2) == 1, idx_y_c(i) = hits_global(h);
        elseif ori(3) == 1, idx_z_c(i) = hits_global(h);
        else
            error('Cerebellum location %d: unexpected orientation [%.1f %.1f %.1f]', ...
                i, ori(1), ori(2), ori(3));
        end
    end
end

assert(all(idx_x_c > 0) && all(idx_y_c > 0) && all(idx_z_c > 0), ...
    'Some cerebellar orientations not matched');

fprintf('Cerebellum: %d unique locations x 3 orientations\n', nLoc_cereb);

% Build intermediate results matrices
sv_bem_crb   = cat(3, sensor_values_bem(:,   idx_x_c), ...
                        sensor_values_bem(:,   idx_y_c), ...
                        sensor_values_bem(:,   idx_z_c));

sv_nolte_crb = cat(3, sensor_values_nolte(:, idx_x_c), ...
                        sensor_values_nolte(:, idx_y_c), ...
                        sensor_values_nolte(:, idx_z_c));

sv_fem_crb   = cat(3, sensor_values_fem(:,   idx_x_c), ...
                        sensor_values_fem(:,   idx_y_c), ...
                        sensor_values_fem(:,   idx_z_c));

fprintf('sv_fem_crb: %d channels x %d locations x 3 orientations\n', ...
    size(sv_fem_crb,1), nLoc_cereb);

% Verify source-to-leadfield ordering
assert(isequal( ...
    subcortex_pos_unique, ...
    unique(sourcemodel.pos(subcortex_mask,:), 'rows')));

assert(isequal( ...
    cerebellum_pos_unique, ...
    unique(sourcemodel.pos(cerebellum_mask,:), 'rows')));

assert(size(sv_fem_sub,2) == size(subcortex_pos_unique,1));
assert(size(sv_fem_crb,2) == size(cerebellum_pos_unique,1));

%% Verify that XYZ indices correspond to the correct source locations

% Subcortex
assert(isequal(sourcemodel.pos(idx_x,:), subcortex_pos_unique));
assert(isequal(sourcemodel.pos(idx_y,:), subcortex_pos_unique));
assert(isequal(sourcemodel.pos(idx_z,:), subcortex_pos_unique));

% Cerebellum
assert(isequal(sourcemodel.pos(idx_x_c,:), cerebellum_pos_unique));
assert(isequal(sourcemodel.pos(idx_y_c,:), cerebellum_pos_unique));
assert(isequal(sourcemodel.pos(idx_z_c,:), cerebellum_pos_unique));

fprintf('Subcortical and cerebellar XYZ source ordering verified.\n');

%% Cerebellum SVD decomposition: find radial and tangential directions per source

nChan_bem_crb   = size(sv_bem_crb,   1);
nChan_nolte_crb = size(sv_nolte_crb, 1);
nChan_fem_crb   = size(sv_fem_crb,   1);

% preallocate: nChan x nLoc for each component
sv_bem_crb_tan1   = zeros(nChan_bem_crb,   nLoc_cereb);
sv_bem_crb_tan2   = zeros(nChan_bem_crb,   nLoc_cereb);
sv_bem_crb_rad    = zeros(nChan_bem_crb,   nLoc_cereb);

sv_nolte_crb_tan1 = zeros(nChan_nolte_crb, nLoc_cereb);
sv_nolte_crb_tan2 = zeros(nChan_nolte_crb, nLoc_cereb);
sv_nolte_crb_rad  = zeros(nChan_nolte_crb, nLoc_cereb);

sv_fem_crb_tan1 = zeros(nChan_fem_crb,nLoc_cereb);
sv_fem_crb_tan2 = zeros(nChan_fem_crb,nLoc_cereb);
sv_fem_crb_rad  = zeros(nChan_fem_crb,nLoc_cereb);

for i = 1:nLoc_cereb
    L_bem   = squeeze(sv_bem_crb(:,   i, :));
    L_nolte = squeeze(sv_nolte_crb(:, i, :));
    L_fem   = squeeze(sv_fem_crb(:,   i, :));

    [U, S, ~] = svd(L_bem,   'econ');
    sv_bem_crb_tan1(:,i) = U(:,1) * S(1,1);
    sv_bem_crb_tan2(:,i) = U(:,2) * S(2,2);
    sv_bem_crb_rad(:,i)  = U(:,3) * S(3,3);

    [U, S, ~] = svd(L_nolte, 'econ');
    sv_nolte_crb_tan1(:,i) = U(:,1) * S(1,1);
    sv_nolte_crb_tan2(:,i) = U(:,2) * S(2,2);
    sv_nolte_crb_rad(:,i)  = U(:,3) * S(3,3);

    [U, S, ~] = svd(L_fem,   'econ');
    sv_fem_crb_tan1(:,i) = U(:,1) * S(1,1);
    sv_fem_crb_tan2(:,i) = U(:,2) * S(2,2);
    sv_fem_crb_rad(:,i)  = U(:,3) * S(3,3);
end

fprintf('SVD done: %d cerebellar locations\n', nLoc_cereb);
fprintf('Mean singular values — BEM:   tan1=%.2e  tan2=%.2e  rad=%.2e\n', ...
    mean(vecnorm(sv_bem_crb_tan1)),   mean(vecnorm(sv_bem_crb_tan2)),   mean(vecnorm(sv_bem_crb_rad)));
fprintf('Mean singular values — Nolte: tan1=%.2e  tan2=%.2e  rad=%.2e\n', ...
    mean(vecnorm(sv_nolte_crb_tan1)), mean(vecnorm(sv_nolte_crb_tan2)), mean(vecnorm(sv_nolte_crb_rad)));
fprintf('Mean singular values — FEM:   tan1=%.2e  tan2=%.2e  rad=%.2e\n', ...
    mean(vecnorm(sv_fem_crb_tan1)),   mean(vecnorm(sv_fem_crb_tan2)),   mean(vecnorm(sv_fem_crb_rad)));

%% Define sensor layout masks

sensors_face             = grad.chanpos(:,1) > -0.5 & ...
                          grad.chanpos(:,2) > -0.01 & ...
                          grad.chanpos(:,3) < -0.02;
sensors_neck             = grad.chanpos(:,1) > -0.5 & ...
                          grad.chanpos(:,2) > -0.5  & ...
                          grad.chanpos(:,3) < -0.07;

chan_mask_full            = true(size(grad.chanpos,1), 1);
chan_mask_no_neck         = ~sensors_neck;
chan_mask_no_face         = ~sensors_face;
chan_mask_no_face_no_neck = ~sensors_face & ~sensors_neck;
chan_mask_no_scalp        = sensors_face & sensors_neck;

grad_full            = grad;
grad_no_neck         = subset_grad(grad, chan_mask_no_neck);
grad_no_face         = subset_grad(grad, chan_mask_no_face);
grad_no_face_no_neck = subset_grad(grad, chan_mask_no_face_no_neck);
grad_no_scalp        = subset_grad(grad, chan_mask_no_scalp);

% Channel counts

fprintf('\nChannel counts:\n');
fprintf('Full:              %d channels\n', ...
    sum(chan_mask_full));

fprintf('No face:           %d channels (%d face channels removed)\n', ...
    sum(chan_mask_no_face), ...
    sum(sensors_face));

fprintf('No neck:           %d channels (%d neck channels removed)\n', ...
    sum(chan_mask_no_neck), ...
    sum(sensors_neck));

fprintf('No face + no neck: %d channels\n', ...
    sum(chan_mask_no_face_no_neck));

fprintf('No scalp:          %d channels\n', ...
    sum(chan_mask_no_scalp));


% Metrics for no-face array

pos_unique_no_face = unique(grad_no_face.chanpos, 'rows', 'stable') * 1000;
[~, D] = knnsearch(pos_unique_no_face, pos_unique_no_face, 'K', 2);
D_nearest = D(:,2);

meanDist_no_face = mean(D_nearest);
sdDist_no_face   = std(D_nearest);

fprintf('\nNo-face sensor array:\n');
fprintf('Unique sensor positions: %d\n', ...
    size(pos_unique_no_face, 1));

fprintf('Mean pairwise distance: %.2f mm\n', ...
    meanDist_no_face);

fprintf('SD pairwise distance: %.2f mm\n', ...
    sdDist_no_face);

% Metrics for no-neck array

pos_unique_no_neck = unique(grad_no_neck.chanpos, 'rows', 'stable') * 1000;
[~, D] = knnsearch(pos_unique_no_neck, pos_unique_no_neck, 'K', 2);
D_nearest = D(:,2);

meanDist_no_neck = mean(D_nearest);
sdDist_no_neck   = std(D_nearest);

fprintf('\nNo-neck sensor array:\n');
fprintf('Unique sensor positions: %d\n', ...
    size(pos_unique_no_neck, 1));

fprintf('Mean pairwise distance: %.2f mm\n', ...
    meanDist_no_neck);

fprintf('SD pairwise distance: %.2f mm\n', ...
    sdDist_no_neck);

% Metrics for standard no-face/no-neck array

pos_unique_no_face_no_neck = unique(grad_no_face_no_neck.chanpos, 'rows', 'stable') * 1000;
[~, D] = knnsearch(pos_unique_no_face_no_neck, pos_unique_no_face_no_neck, 'K', 2);
D_nearest = D(:,2);

meanDist_no_face_no_neck = mean(D_nearest);
sdDist_no_face_no_neck   = std(D_nearest);

fprintf('\nNo-face/no-neck sensor array:\n');
fprintf('Unique sensor positions: %d\n', ...
    size(pos_unique_no_face_no_neck, 1));

fprintf('Mean pairwise distance: %.2f mm\n', ...
    meanDist_no_face_no_neck);

fprintf('SD pairwise distance: %.2f mm\n', ...
    sdDist_no_face_no_neck);

% Plot

figure()
hold on
ft_plot_sens(grad_no_face_no_neck, 'coilshape', 'sphere', 'coil', true, 'orientation', true, 'linelength', 10)
patch('Vertices', scalp_mesh.pos, ...
      'Faces', scalp_mesh.tri, ...
      'FaceAlpha', 1, ...
      'FaceColor', [0.9 0.9 0.9], ...
      'EdgeColor', 'none');
view(-90,0)

figure()
hold on
ft_plot_sens(grad, 'coilshape', 'sphere', 'coil', true, 'orientation', true, 'linelength', 10)
patch('Vertices', scalp_mesh.pos, ...
      'Faces', scalp_mesh.tri, ...
      'FaceAlpha', 1, ...
      'FaceColor', [0.9 0.9 0.9], ...
      'EdgeColor', 'none');
view(-90,0)

%% Align number of sensors per array by thinning

K1_sensor = size(grad_no_face.chanpos,1) / 3;
K2_sensor = size(grad_no_face_no_neck.chanpos,1) / 3;

[grad_thin_match_no_face, chan_mask_thin_no_face] = ...
    thin_grad_even_by_sensor(grad, K1_sensor);

[grad_thin_match_no_face_no_neck, chan_mask_thin_no_face_no_neck] = ...
    thin_grad_even_by_sensor(grad, K2_sensor);

% Plot
figure()
hold on
ft_plot_sens(grad_thin_match_no_face_no_neck, 'coilshape', 'circle', 'coil', true, 'orientation', true)
patch('Vertices', scalp_mesh.pos, ...
      'Faces', scalp_mesh.tri, ...
      'FaceAlpha', 1, ...
      'EdgeColor', 'none');
view(90,0)

figure()
hold on
ft_plot_sens(grad_full, 'coilshape', 'circle', 'coil', true, 'orientation', true)
patch('Vertices', scalp_mesh.pos, ...
      'Faces', scalp_mesh.tri, ...
      'FaceAlpha', 1, ...
      'EdgeColor', 'none');
view(90,0)


%% Build sensor value structs for all layouts for full source model
sv.fem.full             = sensor_values_fem;
sv.fem.no_face          = sensor_values_fem(chan_mask_no_face, :);
sv.fem.no_neck          = sensor_values_fem(chan_mask_no_neck, :);
sv.fem.no_face_no_neck  = sensor_values_fem(chan_mask_no_face_no_neck, :);
sv.fem.no_scalp         = sensor_values_fem(chan_mask_no_scalp, :);
sv.bem.full             = sensor_values_bem;
sv.bem.no_face          = sensor_values_bem(chan_mask_no_face, :);
sv.bem.no_neck          = sensor_values_bem(chan_mask_no_neck, :);
sv.bem.no_face_no_neck  = sensor_values_bem(chan_mask_no_face_no_neck, :);
sv.bem.no_scalp         = sensor_values_bem(chan_mask_no_scalp, :);
sv.nolte.full            = sensor_values_nolte;
sv.nolte.no_face         = sensor_values_nolte(chan_mask_no_face, :);
sv.nolte.no_neck         = sensor_values_nolte(chan_mask_no_neck, :);
sv.nolte.no_face_no_neck = sensor_values_nolte(chan_mask_no_face_no_neck, :);
sv.nolte.no_scalp        = sensor_values_nolte(chan_mask_no_scalp, :);
sv.fem.thin_match_no_face = sensor_values_fem(chan_mask_thin_no_face, :);
sv.fem.thin_match_no_face_no_neck = sensor_values_fem(chan_mask_thin_no_face_no_neck, :);
sv.bem.thin_match_no_face = sensor_values_bem(chan_mask_thin_no_face, :);
sv.bem.thin_match_no_face_no_neck = sensor_values_bem(chan_mask_thin_no_face_no_neck, :);
sv.nolte.thin_match_no_face = sensor_values_nolte(chan_mask_thin_no_face, :);
sv.nolte.thin_match_no_face_no_neck = sensor_values_nolte(chan_mask_thin_no_face_no_neck, :);

%% Build sensor value structs for cortical sources
% =========================
% FEM
% =========================
sv.cortex.fem.full             = sensor_values_fem(:,cortex_mask);
sv.cortex.fem.no_face          = sensor_values_fem(chan_mask_no_face, cortex_mask);
sv.cortex.fem.no_neck          = sensor_values_fem(chan_mask_no_neck, cortex_mask);
sv.cortex.fem.no_face_no_neck  = sensor_values_fem(chan_mask_no_face_no_neck, cortex_mask);
sv.cortex.fem.no_scalp         = sensor_values_fem(chan_mask_no_scalp, cortex_mask);
sv.cortex.fem.thin_match_no_face_no_neck  = sensor_values_fem(chan_mask_thin_no_face_no_neck, cortex_mask);
% =========================
% BEM
% =========================
sv.cortex.bem.full             = sensor_values_bem(:,cortex_mask);
sv.cortex.bem.no_face          = sensor_values_bem(chan_mask_no_face, cortex_mask);
sv.cortex.bem.no_neck          = sensor_values_bem(chan_mask_no_neck, cortex_mask);
sv.cortex.bem.no_face_no_neck  = sensor_values_bem(chan_mask_no_face_no_neck, cortex_mask);
sv.cortex.bem.no_scalp         = sensor_values_bem(chan_mask_no_scalp, cortex_mask);
sv.cortex.bem.thin_match_no_face_no_neck  = sensor_values_bem(chan_mask_thin_no_face_no_neck, cortex_mask);
% =========================
% Nolte
% =========================
sv.cortex.nolte.full             = sensor_values_nolte(:,cortex_mask);
sv.cortex.nolte.no_face          = sensor_values_nolte(chan_mask_no_face, cortex_mask);
sv.cortex.nolte.no_neck          = sensor_values_nolte(chan_mask_no_neck, cortex_mask);
sv.cortex.nolte.no_face_no_neck  = sensor_values_nolte(chan_mask_no_face_no_neck, cortex_mask);
sv.cortex.nolte.no_scalp         = sensor_values_nolte(chan_mask_no_scalp, cortex_mask);
sv.cortex.nolte.thin_match_no_face_no_neck  = sensor_values_nolte(chan_mask_thin_no_face_no_neck, cortex_mask);

%% Build sensor value structs for subcortical SVD components
% =========================
% FEM
% =========================
sv.subcortex.fem.xyz.full            = sv_fem_sub;
sv.subcortex.fem.xyz.no_face         = sv_fem_sub(chan_mask_no_face,:,:);
sv.subcortex.fem.xyz.no_neck         = sv_fem_sub(chan_mask_no_neck,:,:);
sv.subcortex.fem.xyz.no_face_no_neck = sv_fem_sub(chan_mask_no_face_no_neck,:,:);
sv.subcortex.fem.xyz.no_scalp        = sv_fem_sub(chan_mask_no_scalp,:,:);
sv.subcortex.fem.xyz.thin_match_no_face_no_neck = sv_fem_sub(chan_mask_thin_no_face_no_neck,:,:);
sv.subcortex.fem.tan1.full            = sv_fem_sub_tan1;
sv.subcortex.fem.tan1.no_face         = sv_fem_sub_tan1(chan_mask_no_face,:);
sv.subcortex.fem.tan1.no_neck         = sv_fem_sub_tan1(chan_mask_no_neck,:);
sv.subcortex.fem.tan1.no_face_no_neck = sv_fem_sub_tan1(chan_mask_no_face_no_neck,:);
sv.subcortex.fem.tan1.no_scalp        = sv_fem_sub_tan1(chan_mask_no_scalp,:);
sv.subcortex.fem.tan1.thin_match_no_face_no_neck = sv_fem_sub_tan1(chan_mask_thin_no_face_no_neck,:);
sv.subcortex.fem.tan2.full            = sv_fem_sub_tan2;
sv.subcortex.fem.tan2.no_face         = sv_fem_sub_tan2(chan_mask_no_face,:);
sv.subcortex.fem.tan2.no_neck         = sv_fem_sub_tan2(chan_mask_no_neck,:);
sv.subcortex.fem.tan2.no_face_no_neck = sv_fem_sub_tan2(chan_mask_no_face_no_neck,:);
sv.subcortex.fem.tan2.no_scalp        = sv_fem_sub_tan2(chan_mask_no_scalp,:);
sv.subcortex.fem.tan2.thin_match_no_face_no_neck = sv_fem_sub_tan2(chan_mask_thin_no_face_no_neck,:);
sv_fem_sub_tan_all                    = (abs(sv_fem_sub_tan1) + abs(sv_fem_sub_tan2)) /2;
sv.subcortex.fem.tan.full             = sv_fem_sub_tan_all;
sv.subcortex.fem.tan.no_face          = sv_fem_sub_tan_all(chan_mask_no_face,:);
sv.subcortex.fem.tan.no_neck          = sv_fem_sub_tan_all(chan_mask_no_neck,:);
sv.subcortex.fem.tan.no_face_no_neck  = sv_fem_sub_tan_all(chan_mask_no_face_no_neck,:);
sv.subcortex.fem.tan.no_scalp         = sv_fem_sub_tan_all(chan_mask_no_scalp,:);
sv.subcortex.fem.tan.thin_match_no_face_no_neck  = sv_fem_sub_tan_all(chan_mask_thin_no_face_no_neck,:);
sv.subcortex.fem.rad.full             = sv_fem_sub_rad;
sv.subcortex.fem.rad.no_face          = sv_fem_sub_rad(chan_mask_no_face,:);
sv.subcortex.fem.rad.no_neck          = sv_fem_sub_rad(chan_mask_no_neck,:);
sv.subcortex.fem.rad.no_face_no_neck  = sv_fem_sub_rad(chan_mask_no_face_no_neck,:);
sv.subcortex.fem.rad.no_scalp         = sv_fem_sub_rad(chan_mask_no_scalp,:);
sv.subcortex.fem.rad.thin_match_no_face_no_neck  = sv_fem_sub_rad(chan_mask_thin_no_face_no_neck,:);

% =========================
% BEM
% =========================
sv.subcortex.bem.xyz.full            = sv_bem_sub;
sv.subcortex.bem.xyz.no_face         = sv_bem_sub(chan_mask_no_face,:,:);
sv.subcortex.bem.xyz.no_neck         = sv_bem_sub(chan_mask_no_neck,:,:);
sv.subcortex.bem.xyz.no_face_no_neck = sv_bem_sub(chan_mask_no_face_no_neck,:,:);
sv.subcortex.bem.xyz.thin_match_no_face_no_neck = sv_bem_sub(chan_mask_thin_no_face_no_neck,:,:);
sv.subcortex.bem.tan1.full            = sv_bem_sub_tan1;
sv.subcortex.bem.tan1.no_face         = sv_bem_sub_tan1(chan_mask_no_face,:);
sv.subcortex.bem.tan1.no_neck         = sv_bem_sub_tan1(chan_mask_no_neck,:);
sv.subcortex.bem.tan1.no_face_no_neck = sv_bem_sub_tan1(chan_mask_no_face_no_neck,:);
sv.subcortex.bem.tan1.thin_match_no_face_no_neck = sv_bem_sub_tan1(chan_mask_thin_no_face_no_neck,:);
sv.subcortex.bem.tan2.full            = sv_bem_sub_tan2;
sv.subcortex.bem.tan2.no_face         = sv_bem_sub_tan2(chan_mask_no_face,:);
sv.subcortex.bem.tan2.no_neck         = sv_bem_sub_tan2(chan_mask_no_neck,:);
sv.subcortex.bem.tan2.no_face_no_neck = sv_bem_sub_tan2(chan_mask_no_face_no_neck,:);
sv.subcortex.bem.tan2.thin_match_no_face_no_neck = sv_bem_sub_tan2(chan_mask_thin_no_face_no_neck,:);
sv_bem_sub_tan_all                    = (abs(sv_bem_sub_tan1) + abs(sv_bem_sub_tan2)) /2;
sv.subcortex.bem.tan.full             = sv_bem_sub_tan_all;
sv.subcortex.bem.tan.no_face          = sv_bem_sub_tan_all(chan_mask_no_face,:);
sv.subcortex.bem.tan.no_neck          = sv_bem_sub_tan_all(chan_mask_no_neck,:);
sv.subcortex.bem.tan.no_face_no_neck  = sv_bem_sub_tan_all(chan_mask_no_face_no_neck,:);
sv.subcortex.bem.tan.thin_match_no_face_no_neck  = sv_bem_sub_tan_all(chan_mask_thin_no_face_no_neck,:);
sv.subcortex.bem.rad.full             = sv_bem_sub_rad;
sv.subcortex.bem.rad.no_face          = sv_bem_sub_rad(chan_mask_no_face,:);
sv.subcortex.bem.rad.no_neck          = sv_bem_sub_rad(chan_mask_no_neck,:);
sv.subcortex.bem.rad.no_face_no_neck  = sv_bem_sub_rad(chan_mask_no_face_no_neck,:);
sv.subcortex.bem.rad.thin_match_no_face_no_neck  = sv_bem_sub_rad(chan_mask_thin_no_face_no_neck,:);

% =========================
% Nolte
% =========================
sv.subcortex.nolte.xyz.full            = sv_nolte_sub;
sv.subcortex.nolte.xyz.no_face         = sv_nolte_sub(chan_mask_no_face,:,:);
sv.subcortex.nolte.xyz.no_neck         = sv_nolte_sub(chan_mask_no_neck,:,:);
sv.subcortex.nolte.xyz.no_face_no_neck = sv_nolte_sub(chan_mask_no_face_no_neck,:,:);
sv.subcortex.nolte.xyz.thin_match_no_face_no_neck = sv_nolte_sub(chan_mask_thin_no_face_no_neck,:,:);
sv.subcortex.nolte.tan1.full            = sv_nolte_sub_tan1;
sv.subcortex.nolte.tan1.no_face         = sv_nolte_sub_tan1(chan_mask_no_face,:);
sv.subcortex.nolte.tan1.no_neck         = sv_nolte_sub_tan1(chan_mask_no_neck,:);
sv.subcortex.nolte.tan1.no_face_no_neck = sv_nolte_sub_tan1(chan_mask_no_face_no_neck,:);
sv.subcortex.nolte.tan1.thin_match_no_face_no_neck = sv_nolte_sub_tan1(chan_mask_thin_no_face_no_neck,:);
sv.subcortex.nolte.tan2.full            = sv_nolte_sub_tan2;
sv.subcortex.nolte.tan2.no_face         = sv_nolte_sub_tan2(chan_mask_no_face,:);
sv.subcortex.nolte.tan2.no_neck         = sv_nolte_sub_tan2(chan_mask_no_neck,:);
sv.subcortex.nolte.tan2.no_face_no_neck = sv_nolte_sub_tan2(chan_mask_no_face_no_neck,:);
sv.subcortex.nolte.tan2.thin_match_no_face_no_neck = sv_nolte_sub_tan2(chan_mask_thin_no_face_no_neck,:);
sv_nolte_sub_tan_all                    = (abs(sv_nolte_sub_tan1) + abs(sv_nolte_sub_tan2)) /2;
sv.subcortex.nolte.tan.full             = sv_nolte_sub_tan_all;
sv.subcortex.nolte.tan.no_face          = sv_nolte_sub_tan_all(chan_mask_no_face,:);
sv.subcortex.nolte.tan.no_neck          = sv_nolte_sub_tan_all(chan_mask_no_neck,:);
sv.subcortex.nolte.tan.no_face_no_neck  = sv_nolte_sub_tan_all(chan_mask_no_face_no_neck,:);
sv.subcortex.nolte.tan.thin_match_no_face_no_neck  = sv_nolte_sub_tan_all(chan_mask_thin_no_face_no_neck,:);
sv.subcortex.nolte.rad.full             = sv_nolte_sub_rad;
sv.subcortex.nolte.rad.no_face          = sv_nolte_sub_rad(chan_mask_no_face,:);
sv.subcortex.nolte.rad.no_neck          = sv_nolte_sub_rad(chan_mask_no_neck,:);
sv.subcortex.nolte.rad.no_face_no_neck  = sv_nolte_sub_rad(chan_mask_no_face_no_neck,:);
sv.subcortex.nolte.rad.thin_match_no_face_no_neck  = sv_nolte_sub_rad(chan_mask_thin_no_face_no_neck,:);

%% Build sensor value structs for cerebellar SVD components
% =========================
% FEM
% =========================
sv.cerebellum.fem.xyz.full            = sv_fem_crb;
sv.cerebellum.fem.xyz.no_face         = sv_fem_crb(chan_mask_no_face,:,:);
sv.cerebellum.fem.xyz.no_neck         = sv_fem_crb(chan_mask_no_neck,:,:);
sv.cerebellum.fem.xyz.no_face_no_neck = sv_fem_crb(chan_mask_no_face_no_neck,:,:);
sv.cerebellum.fem.xyz.no_scalp        = sv_fem_crb(chan_mask_no_scalp,:,:);
sv.cerebellum.fem.xyz.thin_match_no_face_no_neck = sv_fem_crb(chan_mask_thin_no_face_no_neck,:,:);
sv.cerebellum.fem.tan1.full            = sv_fem_crb_tan1;
sv.cerebellum.fem.tan1.no_face         = sv_fem_crb_tan1(chan_mask_no_face,:);
sv.cerebellum.fem.tan1.no_neck         = sv_fem_crb_tan1(chan_mask_no_neck,:);
sv.cerebellum.fem.tan1.no_face_no_neck = sv_fem_crb_tan1(chan_mask_no_face_no_neck,:);
sv.cerebellum.fem.tan1.no_scalp        = sv_fem_crb_tan1(chan_mask_no_scalp,:);
sv.cerebellum.fem.tan1.thin_match_no_face_no_neck = sv_fem_crb_tan1(chan_mask_thin_no_face_no_neck,:);
sv.cerebellum.fem.tan2.full            = sv_fem_crb_tan2;
sv.cerebellum.fem.tan2.no_face         = sv_fem_crb_tan2(chan_mask_no_face,:);
sv.cerebellum.fem.tan2.no_neck         = sv_fem_crb_tan2(chan_mask_no_neck,:);
sv.cerebellum.fem.tan2.no_face_no_neck = sv_fem_crb_tan2(chan_mask_no_face_no_neck,:);
sv.cerebellum.fem.tan2.no_scalp        = sv_fem_crb_tan2(chan_mask_no_scalp,:);
sv.cerebellum.fem.tan2.thin_match_no_face_no_neck = sv_fem_crb_tan2(chan_mask_thin_no_face_no_neck,:);
sv_fem_crb_tan_all                     = (abs(sv_fem_crb_tan1) + abs(sv_fem_crb_tan2)) /2;
sv.cerebellum.fem.tan.full             = sv_fem_crb_tan_all;
sv.cerebellum.fem.tan.no_face          = sv_fem_crb_tan_all(chan_mask_no_face,:);
sv.cerebellum.fem.tan.no_neck          = sv_fem_crb_tan_all(chan_mask_no_neck,:);
sv.cerebellum.fem.tan.no_face_no_neck  = sv_fem_crb_tan_all(chan_mask_no_face_no_neck,:);
sv.cerebellum.fem.tan.no_scalp         = sv_fem_crb_tan_all(chan_mask_no_scalp,:);
sv.cerebellum.fem.tan.thin_match_no_face_no_neck = sv_fem_crb_tan_all(chan_mask_thin_no_face_no_neck,:);
sv.cerebellum.fem.rad.full             = sv_fem_crb_rad;
sv.cerebellum.fem.rad.no_face          = sv_fem_crb_rad(chan_mask_no_face,:);
sv.cerebellum.fem.rad.no_neck          = sv_fem_crb_rad(chan_mask_no_neck,:);
sv.cerebellum.fem.rad.no_face_no_neck  = sv_fem_crb_rad(chan_mask_no_face_no_neck,:);
sv.cerebellum.fem.rad.no_scalp         = sv_fem_crb_rad(chan_mask_no_scalp,:);
sv.cerebellum.fem.rad.thin_match_no_face_no_neck = sv_fem_crb_rad(chan_mask_thin_no_face_no_neck,:);

% =========================
% BEM
% =========================
sv.cerebellum.bem.xyz.full            = sv_bem_crb;
sv.cerebellum.bem.xyz.no_face         = sv_bem_crb(chan_mask_no_face,:,:);
sv.cerebellum.bem.xyz.no_neck         = sv_bem_crb(chan_mask_no_neck,:,:);
sv.cerebellum.bem.xyz.no_face_no_neck = sv_bem_crb(chan_mask_no_face_no_neck,:,:);
sv.cerebellum.bem.xyz.thin_match_no_face_no_neck = sv_bem_crb(chan_mask_thin_no_face_no_neck,:,:);
sv.cerebellum.bem.tan1.full            = sv_bem_crb_tan1;
sv.cerebellum.bem.tan1.no_face         = sv_bem_crb_tan1(chan_mask_no_face,:);
sv.cerebellum.bem.tan1.no_neck         = sv_bem_crb_tan1(chan_mask_no_neck,:);
sv.cerebellum.bem.tan1.no_face_no_neck = sv_bem_crb_tan1(chan_mask_no_face_no_neck,:);
sv.cerebellum.bem.tan1.thin_match_no_face_no_neck = sv_bem_crb_tan1(chan_mask_thin_no_face_no_neck,:);
sv.cerebellum.bem.tan2.full            = sv_bem_crb_tan2;
sv.cerebellum.bem.tan2.no_face         = sv_bem_crb_tan2(chan_mask_no_face,:);
sv.cerebellum.bem.tan2.no_neck         = sv_bem_crb_tan2(chan_mask_no_neck,:);
sv.cerebellum.bem.tan2.no_face_no_neck = sv_bem_crb_tan2(chan_mask_no_face_no_neck,:);
sv.cerebellum.bem.tan2.thin_match_no_face_no_neck = sv_bem_crb_tan2(chan_mask_thin_no_face_no_neck,:);
sv_bem_crb_tan_all                     = (abs(sv_bem_crb_tan1) + abs(sv_bem_crb_tan2)) /2;
sv.cerebellum.bem.tan.full             = sv_bem_crb_tan_all;
sv.cerebellum.bem.tan.no_face          = sv_bem_crb_tan_all(chan_mask_no_face,:);
sv.cerebellum.bem.tan.no_neck          = sv_bem_crb_tan_all(chan_mask_no_neck,:);
sv.cerebellum.bem.tan.no_face_no_neck  = sv_bem_crb_tan_all(chan_mask_no_face_no_neck,:);
sv.cerebellum.bem.tan.thin_match_no_face_no_neck = sv_bem_crb_tan_all(chan_mask_thin_no_face_no_neck,:);
sv.cerebellum.bem.rad.full             = sv_bem_crb_rad;
sv.cerebellum.bem.rad.no_face          = sv_bem_crb_rad(chan_mask_no_face,:);
sv.cerebellum.bem.rad.no_neck          = sv_bem_crb_rad(chan_mask_no_neck,:);
sv.cerebellum.bem.rad.no_face_no_neck  = sv_bem_crb_rad(chan_mask_no_face_no_neck,:);
sv.cerebellum.bem.rad.thin_match_no_face_no_neck = sv_bem_crb_rad(chan_mask_thin_no_face_no_neck,:);

% =========================
% Nolte
% =========================
sv.cerebellum.nolte.xyz.full            = sv_nolte_crb;
sv.cerebellum.nolte.xyz.no_face         = sv_nolte_crb(chan_mask_no_face,:,:);
sv.cerebellum.nolte.xyz.no_neck         = sv_nolte_crb(chan_mask_no_neck,:,:);
sv.cerebellum.nolte.xyz.no_face_no_neck = sv_nolte_crb(chan_mask_no_face_no_neck,:,:);
sv.cerebellum.nolte.xyz.thin_match_no_face_no_neck = sv_nolte_crb(chan_mask_thin_no_face_no_neck,:,:);
sv.cerebellum.nolte.tan1.full            = sv_nolte_crb_tan1;
sv.cerebellum.nolte.tan1.no_face         = sv_nolte_crb_tan1(chan_mask_no_face,:);
sv.cerebellum.nolte.tan1.no_neck         = sv_nolte_crb_tan1(chan_mask_no_neck,:);
sv.cerebellum.nolte.tan1.no_face_no_neck = sv_nolte_crb_tan1(chan_mask_no_face_no_neck,:);
sv.cerebellum.nolte.tan1.thin_match_no_face_no_neck = sv_nolte_crb_tan1(chan_mask_thin_no_face_no_neck,:);
sv.cerebellum.nolte.tan2.full            = sv_nolte_crb_tan2;
sv.cerebellum.nolte.tan2.no_face         = sv_nolte_crb_tan2(chan_mask_no_face,:);
sv.cerebellum.nolte.tan2.no_neck         = sv_nolte_crb_tan2(chan_mask_no_neck,:);
sv.cerebellum.nolte.tan2.no_face_no_neck = sv_nolte_crb_tan2(chan_mask_no_face_no_neck,:);
sv.cerebellum.nolte.tan2.thin_match_no_face_no_neck = sv_nolte_crb_tan2(chan_mask_thin_no_face_no_neck,:);
sv_nolte_crb_tan_all                     = (abs(sv_nolte_crb_tan1) + abs(sv_nolte_crb_tan2)) /2;
sv.cerebellum.nolte.tan.full             = sv_nolte_crb_tan_all;
sv.cerebellum.nolte.tan.no_face          = sv_nolte_crb_tan_all(chan_mask_no_face,:);
sv.cerebellum.nolte.tan.no_neck          = sv_nolte_crb_tan_all(chan_mask_no_neck,:);
sv.cerebellum.nolte.tan.no_face_no_neck  = sv_nolte_crb_tan_all(chan_mask_no_face_no_neck,:);
sv.cerebellum.nolte.tan.thin_match_no_face_no_neck = sv_nolte_crb_tan_all(chan_mask_thin_no_face_no_neck,:);
sv.cerebellum.nolte.rad.full             = sv_nolte_crb_rad;
sv.cerebellum.nolte.rad.no_face          = sv_nolte_crb_rad(chan_mask_no_face,:);
sv.cerebellum.nolte.rad.no_neck          = sv_nolte_crb_rad(chan_mask_no_neck,:);
sv.cerebellum.nolte.rad.no_face_no_neck  = sv_nolte_crb_rad(chan_mask_no_face_no_neck,:);
sv.cerebellum.nolte.rad.thin_match_no_face_no_neck = sv_nolte_crb_rad(chan_mask_thin_no_face_no_neck,:);

%% Run analysis

% ===== SETTINGS =====

source_region       = 'cerebellum';          % 'cortex' | 'subcortex' | 'cerebellum'
source_orientation  = 'xyz';                 % SUBCORTEX & CEREBELLUM ONLY! [] | 'xyz' | 'tan' | 'tan1' | 'tan2' | 'rad' | 'x' | 'y' | 'z'
sensor_config_ref   = 'full';     % reference sensor config
sensor_config_test  = 'full';                % test sensor config
sensor_axis_ref     = 'R';                 % 'R' | 'T1' | 'T2' | 'TT' | 'RTT'
sensor_axis_test    = 'R';                 % 'R' | 'T1' | 'T2' | 'TT' | 'RTT'
compare_sensor_axes = false;                  % true = compare R vs T1+T2
forward_model_ref   = 'fem';                 % reference forward model
forward_model_test  = 'nolte';                 % test forward model
metric_type         = 'mag';                 % 'sensitivity' | 'sensitivity_delta' | 'cc' | 're' | 'rdm' | 'mag' | 'snr' | 'snr_delta' | 'signal_loss' | 'signal_gain' | 'info_capacity'
dipole_strength     = 10;                    % dipole moment in nA·m
plot_type           = 'cross_sections';      % 'surface' | 'pointcloud' | 'cross_sections'
display_mesh        = 'inflated';            % 'original' | 'inflated' (surface plots only)
panel_label         = 'A';  
add_to_prev_plot    = false;                  % whether to create a new plot or add to existing plot

% =========================================================
% DISPLAY MESH SELECTION FOR PLOTTING
% =========================================================
disp_mesh = [];
if strcmp(display_mesh,'inflated')
    disp_mesh = cortex_surface_inflated;
end

% =========================================================
% SOURCE REGION SELECTION
% =========================================================
switch source_region
    case 'whole_brain'
        surface_type = 'whole_brain';
    case 'cortex'
        src_mask = cortex_mask;
        src_surf = cortex_surface;
        surface_type = 'cortex';
    case 'subcortex'
        src_mask = subcortex_mask;
        src_surf = subcortex_surface;
        surface_type = 'subcortex';
    case 'cerebellum'
        src_mask = cerebellum_mask;
        % src_surf = cerebellum_surface;
        surface_type = 'cerebellum';
    otherwise
        error('Unknown source region: %s', source_region);
end

fprintf('Selected source region: %s\n', source_region);

% =========================================================
% SOURCE ORIENTATION SELECTION
% =========================================================
switch source_region
    case {'whole_brain', 'cortex'}
    case {'subcortex','cerebellum'}
        switch source_orientation
            case 'x'
                src_mask = src_mask & src_ori(:,1) == 1;
            case 'y'
                src_mask = src_mask & src_ori(:,2) == 1;
            case 'z'
                src_mask = src_mask & src_ori(:,3) == 1;
            case {'xyz', 'tan', 'tan1','tan2', 'rad'}
                src_mask = src_mask;
            otherwise
                error('Unknown source orientatin: %s', source_orientation);
        end
    otherwise
        error('Unknown source region: %s', source_region);
end

% =========================================================
% SOURCE LOCATION SELECTION
% =========================================================

switch source_region
    case 'whole_brain'
        source_location = double(sourcemodel.pos);
        source_ori = double(sourcemodel.ori);
    case 'cortex'
        source_location = double(sourcemodel.pos(src_mask,:));
        source_ori = double(sourcemodel.ori(src_mask,:));
    case {'subcortex', 'cerebellum'}
        switch source_orientation
            case {'x','y','z'}
                source_location = double(sourcemodel.pos(src_mask,:));
                source_ori = double(sourcemodel.ori(src_mask,:));
            case {'tan', 'tan1', 'tan2', 'rad', 'xyz'}
                source_location = double(unique(sourcemodel.pos(src_mask,:),'rows'));
                source_ori = double(unique(sourcemodel.ori(src_mask,:),'rows'));
        end
    otherwise
        error('Unknown source region: %s', source_region);
end

% =========================================================
% SENSOR ARRAY CONFIG
% =========================================================

switch sensor_config_ref
    case 'full',                     grad_ref = grad_full;
    case 'no_neck',                  grad_ref = grad_no_neck;
    case 'no_face',                  grad_ref = grad_no_face;
    case 'no_face_no_neck',          grad_ref = grad_no_face_no_neck;
    case 'no_scalp',                 grad_ref = grad_no_scalp;
    case 'thin_match_no_face',       grad_ref = grad_thin_match_no_face;
    case 'thin_match_no_face_no_neck', grad_ref = grad_thin_match_no_face_no_neck;
    otherwise, error('Unknown sensor_config_ref: %s', sensor_config_ref);
end

switch sensor_config_test
    case 'full',                     grad_test = grad_full;
    case 'no_neck',                  grad_test = grad_no_neck;
    case 'no_face',                  grad_test = grad_no_face;
    case 'no_face_no_neck',          grad_test = grad_no_face_no_neck;
    case 'no_scalp',                 grad_test = grad_no_scalp;
    case 'thin_match_no_face',       grad_test = grad_thin_match_no_face;
    case 'thin_match_no_face_no_neck', grad_test = grad_thin_match_no_face_no_neck;
    otherwise, error('Unknown sensor_config_test: %s', sensor_config_test);
end

% =========================================================
% LEADFIELDS
% =========================================================

switch source_region
    case 'whole_brain'
        lf_ref  = sv.(forward_model_ref).(sensor_config_ref);
        lf_test = sv.(forward_model_test).(sensor_config_test);
    case 'cortex'
        lf_ref  = sv.cortex.(forward_model_ref).(sensor_config_ref);
        lf_test = sv.cortex.(forward_model_test).(sensor_config_test);
    case 'subcortex'
        switch source_orientation
            case {'x','y','z'}
                lf_ref  = sv.(forward_model_ref).(sensor_config_ref)(:, src_mask);
                lf_test = sv.(forward_model_test).(sensor_config_test)(:, src_mask);
            case {'tan', 'tan1', 'tan2', 'rad', 'xyz'}
                lf_ref  = sv.subcortex.(forward_model_ref).(source_orientation).(sensor_config_ref);
                lf_test = sv.subcortex.(forward_model_test).(source_orientation).(sensor_config_test);
        end
    case 'cerebellum'
        switch source_orientation
            case {'x','y','z'}
                lf_ref  = sv.(forward_model_ref).(sensor_config_ref)(:, src_mask);
                lf_test = sv.(forward_model_test).(sensor_config_test)(:, src_mask);
            case {'tan', 'tan1', 'tan2', 'rad', 'xyz'}
                lf_ref  = sv.cerebellum.(forward_model_ref).(source_orientation).(sensor_config_ref);
                lf_test = sv.cerebellum.(forward_model_test).(source_orientation).(sensor_config_test);
        end
end

% =========================================================
% SELECT SENSOR AXIS
% =========================================================

if compare_sensor_axes

    % Radial channels
    lf_ref_R  = select_sensor_axis(lf_ref, grad_ref, 'R');
    lf_test_R = select_sensor_axis(lf_test, grad_test, 'R');

    % Tangential channels combined
    lf_ref_T = [
        select_sensor_axis(lf_ref, grad_ref, 'T1');
        select_sensor_axis(lf_ref, grad_ref, 'T2')
    ];

    lf_test_T = [
        select_sensor_axis(lf_test, grad_test, 'T1');
        select_sensor_axis(lf_test, grad_test, 'T2')
    ];

end

switch sensor_axis_ref
    case {'R', 'T1', 'T2'}
        lf_ref = select_sensor_axis(lf_ref, grad_ref, sensor_axis_ref);

    case 'TT'
        lf_ref = cat(1, ...
            select_sensor_axis(lf_ref, grad_ref, 'T1'), ...
            select_sensor_axis(lf_ref, grad_ref, 'T2'));

    case 'RTT'
        lf_ref = cat(1, ...
            select_sensor_axis(lf_ref, grad_ref, 'R'), ...
            select_sensor_axis(lf_ref, grad_ref, 'T1'), ...
            select_sensor_axis(lf_ref, grad_ref, 'T2'));

    otherwise
        error('Invalid reference sensor axis: %s', sensor_axis_ref);
end

switch sensor_axis_test
    case {'R', 'T1', 'T2'}
        lf_test = select_sensor_axis(lf_test, grad_test, sensor_axis_test);

    case 'TT'
        lf_test = cat(1, ...
            select_sensor_axis(lf_test, grad_test, 'T1'), ...
            select_sensor_axis(lf_test, grad_test, 'T2'));

    case 'RTT'
        lf_test = cat(1, ...
            select_sensor_axis(lf_test, grad_test, 'R'), ...
            select_sensor_axis(lf_test, grad_test, 'T1'), ...
            select_sensor_axis(lf_test, grad_test, 'T2'));

    otherwise
        error('Invalid test sensor axis: %s', sensor_axis_test);
end


% =========================================================
% ATLAS FOR ANATOMICAL OUTLINE & MRI BACKGROUND
% =========================================================
switch source_region
    case "cortex"
        atlasFile = '';
        atalasIDs = [];
    case "subcortex"
        atlasFile = fullfile(atlasDir,'Tian2020MSA','3T','Subcortex-Only','Tian_Subcortex_S2_3T_1mm.nii.gz');
        atalasIDs = [];
    case "cerebellum"
        atlasFile = fullfile(atlasDir,'tpl-MNI152NLin2009cSym_res-1_atlas-CerebrA_dseg.nii');
        labelFile = fullfile(atlasDir,'tpl-MNI152NLin2009cSym_atlas-CerebA_dseg.tsv');
        lt = readtable(labelFile,'FileType','text','Delimiter','\t','VariableNamingRule','preserve');
        names = strtrim(string(lt.name));
        atalasIDs = double(lt.label( ...
            contains(lower(names),'cerebellum') | ...
            contains(lower(names),'vermal')));
end

% =========================================================
% METRIC COMPUTATION + PLOTTING
% =========================================================
switch metric_type

    % =========================================================
    % SNR (ABSOLUTE TEST)
    % =========================================================
    case 'snr'
    
        % Source dipole strength
        q_nAm = dipole_strength;        % dipole moment in nA·m
        q_Am  = q_nAm * 1e-9;           % convert to A·m
    
        % SNR
        snr_test = compute_snr_single_sensor_axis(lf_test, q_Am);

        % Assign copy to summary struct (later used for depth/orientation analysis)
        Loc_by_region.(char(source_region)) = source_location;
        Ori_by_region.(char(source_region)) = source_ori;
        metric_by_region.(char(source_region)) = snr_test;

        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric3(snr_test, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'SNR (dB)', ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis2(snr_test, source_location, ...
                    'display_unit', 'SNR (dB)', ...
                    'colorbar', true, ...
                    'mri_file', fullfile(nyheadDir, "icbm152_2009b/mni_icbm152_t1_tal_nlin_sym_09b_hires.nii"), ...
                    'mri_alpha', 1, ...
                    'mri_margin_mm', 5, ...
                    'outline_atlas', atlasFile, ...
                    'outline_ids', atalasIDs, ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );
        end

    % =========================================================
    % SNR DELTA (TEST - REF)
    % =========================================================
    case 'snr_delta'
        
        % Source dipole strength
        q_nAm = dipole_strength;  % dipole moment in nA·m
        q_Am  = q_nAm * 1e-9;     % convert to A·m
        
        % SNRs per sensor axis
        snr_ref = compute_snr_two_extrema(lf_ref, q_Am);
        snr_test = compute_snr_two_extrema(lf_test, q_Am);
        % Difference in dB
        snr_delta = snr_test - snr_ref;
        fprintf('Axis %s SNR delta:\n', sensor_axis_test);

        % Assign copy to summary struct (later used for depth/orientation analysis)
        Loc_by_region.(char(source_region)) = source_location;
        Ori_by_region.(char(source_region)) = source_ori;
        metric_by_region.(char(source_region)) = snr_delta;

        valid_delta = isfinite(snr_delta);
        
        snr_increase_vals = snr_delta(snr_delta > 0 & valid_delta);
        snr_identical_vals = snr_delta(snr_delta == 0 & valid_delta);
        snr_decrease_vals = snr_delta(snr_delta < 0 & valid_delta);
        
        fprintf("Median SNR delta across all areas: " + ...
                "%.2f dB (MAD = %.2f dB, n = %d)\n", ...
                median(snr_delta), ...
                mad(snr_delta, 1), ...
                numel(snr_delta));

        nIncrease = numel(snr_increase_vals);
        nIdentical = numel(snr_identical_vals);
        nDecrease = numel(snr_decrease_vals);
        nTotal = nIncrease + nIdentical + nDecrease;
        
        percentIncrease = 100 * nIncrease / nTotal;
        percentIdentical = 100 * nIdentical / nTotal;
        percentDecrease = 100 * nDecrease / nTotal;
        
        fprintf("Median SNR delta across areas with SNR increase: " + ...
                "%.2f dB (MAD = %.2f dB, n = %d, %.1f%% of source locations)\n", ...
                median(snr_increase_vals), ...
                mad(snr_increase_vals, 1), ...
                nIncrease, ...
                percentIncrease);
        
        fprintf("Median SNR delta across areas with SNR identical: " + ...
                "%.2f dB (MAD = %.2f dB, n = %d, %.1f%% of source locations)\n", ...
                median(snr_identical_vals), ...
                mad(snr_identical_vals, 1), ...
                nIdentical, ...
                percentIdentical);

        fprintf("Median SNR delta across areas with SNR decrease: " + ...
                "%.2f dB (MAD = %.2f dB, n = %d, %.1f%% of source locations)\n", ...
                median(snr_decrease_vals), ...
                mad(snr_decrease_vals, 1), ...
                nDecrease, ...
                percentDecrease);

        % Add SNR-based source mask (i.e. to prevent from including low-SNR
        % areas in the comparision
        % Source-wise leadfield strength: L2 norm across sensors
        lf_strength = vecnorm(lf_test, 2, 1);

        % Scale strongest source to SNR = 10
        whole_brain_lf = sv.(forward_model_test).(sensor_config_test);
        whole_brain_lf_strength = vecnorm(whole_brain_lf, 2, 1);
        SNR = 10 * lf_strength / max(whole_brain_lf_strength);

        % SNR mask over sources (exclude sources below -20dB)     
        snrMask = snr_test >= -20;

        % 80th percentile of positive SNR differences
        positive_delta = snr_delta(isfinite(snr_delta) & snr_delta > 0);
        
        clim_high = prctile(positive_delta, 90);

        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric3(snr_delta, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'display_mesh', disp_mesh, ...
                    'source_mask', snrMask, ...
                    'clim_low', 0, ...
                    'clim_high', clim_high, ...
                    'context_mesh', scalp_mesh, ...
                    'positive_only', true, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'Δ SNR (dB)', ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis2(snr_delta, source_location, ...
                    'selected_axes', {'x', 'y', 'z'}, ...
                    'n_slices', 3, ...
                    'display_unit', 'Δ SNR (dB)', ...
                    'source_mask', snrMask, ...
                    'outline', '', ...
                    'clim_low', 0, ...
                    'clim_high', clim_high, ...
                    'colorbar', true, ...
                    'mri_file', fullfile(nyheadDir, "icbm152_2009b/mni_icbm152_t1_tal_nlin_sym_09b_hires.nii"), ...
                    'mri_alpha', 1, ...
                    'mri_margin_mm', 5, ...
                    'outline_atlas', atlasFile, ...
                    'outline_ids', atalasIDs, ...
                    'positive_only', true, ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );
        end
    
    % =========================================================
    % SENSITIVITY MAP
    % =========================================================
    case 'sensitivity'
        
        % Source dipole strength
        q_nAm = dipole_strength;        % dipole moment in nA·m
        q_Am  = q_nAm * 1e-9;           % convert to A·m

        % Leadfield
        L = lf_test;

        % Sensitivity in pT
        s_pT = vecnorm(L, 2, 1) * q_Am * 1e12;
        fprintf('Axis %s sensitivity:\n', sensor_axis_test);
        fprintf('Mean  pT = %.2f pT\n',mean(s_pT(:),'omitnan'))
 
        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric2(s_pT, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'flip_colormap', false, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ...
                    'grad', grad_ref, ...% 'clim', [0, 11], ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'Sensitivity (pT)');

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis(s_pT ,source_location, ...
                    'display_unit', 'Sensitivity (pT)', ...
                    'flip_colormap', false ...
                    );
        end

    % =========================================================
    % SENSITIVITY DELTA (TEST - REF)
    % =========================================================
    case 'sensitivity_delta'
    
        % Source dipole strength
        q_nAm = dipole_strength;        % dipole moment in nA·m
        q_Am  = q_nAm * 1e-9;           % convert to A·m

        % Sensitivity in pT
        s_pT_ref = vecnorm(lf_ref, 2, 1) * q_Am * 1e12;
        s_pT_test = vecnorm(lf_test, 2, 1) * q_Am * 1e12;
    
        s_pT_delta = s_pT_test - s_pT_ref;

        s_pT_delta_mask = s_pT_delta > 0;

        valid_delta = isfinite(s_pT_delta_mask);
        
        s_PT_increase_vals = s_pT_delta(s_pT_delta_mask & valid_delta);
        s_PT_decrease_vals = s_pT_delta(~s_pT_delta_mask & valid_delta);

        nIncrease = numel(s_PT_increase_vals);
        nDecrease = numel(s_PT_decrease_vals);
        nTotal = nIncrease + nDecrease;
        
        percentIncrease = 100 * nIncrease / nTotal;
        percentDecrease = 100 * nDecrease / nTotal;
        
        fprintf("Median sensitivity delta across areas with sensitivity increase: " + ...
                "%.2f dB (MAD = %.2f dB, n = %d, %.1f%% of source locations)\n", ...
                median(s_PT_increase_vals), ...
                mad(s_PT_increase_vals, 1), ...
                nIncrease, ...
                percentIncrease);
        
        fprintf("Median sensitivity delta across areas with sensitivity decrease: " + ...
                "%.2f dB (MAD = %.2f dB, n = %d, %.1f%% of source locations)\n", ...
                median(s_PT_decrease_vals), ...
                mad(s_PT_decrease_vals, 1), ...
                nDecrease, ...
                percentDecrease);

        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric2(s_pT_delta, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'flip_colormap', false, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ...
                    'grad', grad_ref, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'Δ Sensitivity (pT)');

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis(s_pT_delta ,source_location, ...
                    'display_unit', 'Δ Sensitivity (pT)', ...
                    'flip_colormap', false ...
                    );
        end

    % =========================================================
    % CORRELATION COEFFICIENT (CC)
    % =========================================================
    case 'cc'
    
        switch source_region
            case 'cortex'
                [CC, ~] = compute_similarity_metrics_single_sensor_axis(lf_ref, lf_test);
            case {'subcortex','cerebellum'}
                switch source_orientation
                    case 'tan'
                        [CC, ~] = compute_similarity_metrics_single_sensor_axis(lf_ref, lf_test);
                    case 'xyz'
                        [CC, ~] = compute_stacked_similarity_metrics(lf_ref, lf_test, source_orientation);
                end
        end

        % Add SNR-based source mask
        % Source-wise leadfield strength: L2 norm across sensors
        lf_strength = vecnorm(lf_test, 2, 1);

        % Scale strongest source to SNR = 10
        whole_brain_lf = sv.(forward_model_ref).(sensor_config_ref);
        whole_brain_lf_strength = vecnorm(whole_brain_lf, 2, 1);
        SNR = 10 * lf_strength / max(whole_brain_lf_strength);

        % SNR mask over sources
        snrMask = SNR >= 1;

        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric2(CC, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'flip_colormap', true, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ... 
                    'clim_low', 0.5, ... 
                    'clim_high', 1, ...%'source_mask', snrMask, ...
                    'grad', grad_ref, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'Correlation coefficient ({\itr})');

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis(CC ,source_location, ...
                    'display_unit', 'Correlation coefficient ({\itr})', ...
                    'flip_colormap', true, ...
                    'clim_low', 0.5, ...
                    'clim_high', 1 ...
                    );
        end

    % =========================================================
    % RELATIVE ERROR (RE)
    % =========================================================
     case 're'
    
        switch source_region
            case 'cortex'
                [~, RE] = compute_similarity_metrics_single_sensor_axis(lf_ref, lf_test);
            case {'subcortex','cerebellum'}
                switch source_orientation
                    case 'tan'
                        [~, RE] = compute_similarity_metrics_single_sensor_axis(lf_ref, lf_test);
                    case 'xyz'
                        [~, RE] = compute_stacked_similarity_metrics(lf_ref, lf_test, source_orientation);
                end
        end

        % Add SNR-based source mask
        % Source-wise leadfield strength: L2 norm across sensors
        lf_strength = vecnorm(lf_test, 2, 1);

        % Scale strongest source to SNR = 10
        whole_brain_lf = sv.(forward_model_ref).(sensor_config_ref);
        whole_brain_lf_strength = vecnorm(whole_brain_lf, 2, 1);
        SNR = 10 * lf_strength / max(whole_brain_lf_strength);

        % SNR mask over sources
        snrMask = SNR >= 1;

        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric2(RE, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'flip_colormap', false, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ... 
                    'grad', grad_ref, ...% 'source_mask', snrMask, ...
                    'clim_low', 0, ... 
                    'clim_high', 100, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'Relative error (%)');

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis(RE ,source_location, ...
                    'display_unit', 'Relative error (%)', ...
                    'flip_colormap', false, ...
                    'clim_low', 0 ... % 'clim_high', 100 ...
                    );
        end

    % =========================================================
    % RDM %
    % =========================================================
     case 'rdm'

        switch source_region
            case 'cortex'
                [RDM, ~] = compute_rdm_mag_single_sensor_axis(lf_ref, lf_test);
            case {'subcortex','cerebellum'}
                switch source_orientation
                    case 'tan'
                        [RDM, ~] = compute_rdm_mag_single_sensor_axis(lf_ref, lf_test);
                    case 'xyz'
                        [RDM, ~] = compute_stacked_rdm_mag(lf_ref, lf_test, source_orientation);
                end
        end
        
        % Assign copy to summary struct (later used for depth/orientation analysis)
        Loc_by_region.(char(source_region)) = source_location;
        Ori_by_region.(char(source_region)) = source_ori;
        metric_by_region.(char(source_region)) = RDM;

        % Calculate summary stats

        medRDM = median(RDM, 'omitnan');
        madRDM = median(abs(RDM - medRDM), 'omitnan');
        
        fprintf(['Between the %s and %s forward solutions, sources in the %s region ' ...
                 'had an RDM median value of %.2f and a median absolute deviation (MAD) of %.2f.\n'], ...
                 char(forward_model_ref), char(forward_model_test), char(source_region), ...
                 medRDM, madRDM);

        % Exclude NaN values
        validRDM = RDM(~isnan(RDM));
        
        % Calculate summary statistics
        medRDM = median(validRDM);
        madRDM = median(abs(validRDM - medRDM));
        
        minRDM = min(validRDM);
        maxRDM = max(validRDM);
        
        p5RDM  = prctile(validRDM, 5);
        p90RDM = prctile(validRDM, 90);
        p95RDM = prctile(validRDM, 95);
        
        % Report summary statistics
        fprintf(['Between the %s and %s forward solutions, sources in the %s region ' ...
                 'had the following RDM statistics:\n' ...
                 '  Median:          %.2f\n' ...
                 '  MAD:             %.2f\n' ...
                 '  Minimum:         %.2f\n' ...
                 '  5th percentile:  %.2f\n' ...
                 '  90th percentile: %.2f\n' ...
                 '  95th percentile: %.2f\n' ...
                 '  Maximum:         %.2f\n\n'], ...
                 char(forward_model_ref), char(forward_model_test), ...
                 char(source_region), medRDM, madRDM, minRDM, ...
                 p5RDM, p90RDM, p95RDM, maxRDM);
    
        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric3(RDM, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ...
                    'clim_low', 0, ... 
                    'clim_high', 1, ...
                    'grad', grad_ref, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'RDM', ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis2(RDM, source_location, ...
                    'display_unit', 'RDM', ...
                    'n_slices', 3, ...
                    'clim_low', 0, ...
                    'clim_high', 1, ...
                    'colorbar', true, ...
                    'mri_file', fullfile(nyheadDir, "icbm152_2009b/mni_icbm152_t1_tal_nlin_sym_09b_hires.nii"), ...
                    'mri_alpha', 1, ...
                    'mri_margin_mm', 5, ...
                    'outline_atlas', atlasFile, ...
                    'outline_ids', atalasIDs, ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );
        end

     % =========================================================
    % MAG %
    % =========================================================
     case 'mag'
    
        switch source_region
            case 'cortex'
                [~, MAG] = compute_rdm_mag_single_sensor_axis(lf_ref, lf_test);
            case {'subcortex','cerebellum'}
                switch source_orientation
                    case 'tan'
                        [~, MAG] = compute_rdm_mag_single_sensor_axis(lf_ref, lf_test);
                    case 'xyz'
                        [~, MAG] = compute_stacked_rdm_mag(lf_ref, lf_test, source_orientation);
                end
        end

        % Assign copy to summary struct (later used for depth/orientation analysis)
        Loc_by_region.(char(source_region)) = source_location;
        Ori_by_region.(char(source_region)) = source_ori;
        metric_by_region.(char(source_region)) = MAG(:);

        % Calculate summary stats

        medMAG = median(MAG, 'omitnan');
        madMAG = median(abs(MAG - medMAG), 'omitnan');
        
        fprintf(['Between the %s and %s forward solutions, sources in the %s region ' ...
                 'had an MAG median value of %.2f and a median absolute deviation (MAD) of %.2f.\n'], ...
                 char(forward_model_ref), char(forward_model_test), char(source_region), ...
                 medMAG, madMAG);
    
        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric3(MAG, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ...
                    'clim_low', -100, ... 
                    'clim_high', 100, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'MAG (%)', ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis2(MAG, source_location, ...
                    'display_unit', 'MAG (%)', ...
                    'clim_low', -100, ... 
                    'clim_high', 100, ...
                    'colorbar', true, ...
                    'mri_file', fullfile(nyheadDir, "icbm152_2009b/mni_icbm152_t1_tal_nlin_sym_09b_hires.nii"), ...
                    'mri_alpha', 1, ...
                    'mri_margin_mm', 5, ...
                    'outline_atlas', atlasFile, ...
                    'outline_ids', atalasIDs, ...
                    'flip_colormap', false, ...
                    'panel_label', panel_label ...
                    );
        end

    % =========================================================
    % SIGNAL GAIN
    % =========================================================
    case 'signal_gain'
    
        signal_gain = compute_signal_gain_percentage_single_sensor_axis(lf_ref, lf_test);

        fprintf("Median signal gain across all areas: " + ...
                "%.2f %% (MAD = %.2f %%, n = %d)\n", ...
                median(signal_gain), ...
                mad(signal_gain, 1), ...
                numel(signal_gain));

        % Create a mask to retain only gains of 15% and greater
        signal_mask = signal_gain >= 15;

        switch plot_type
            case {'surface','pointcloud'}
                plot_forward_model_metric2(signal_gain, src_surf, source_location, ...
                    'axesNames', sensor_axis_test, ...
                    'surface_type', surface_type, ...
                    'plot_type', plot_type, ...
                    'flip_colormap', false, ...
                    'display_mesh', disp_mesh, ...
                    'context_mesh', scalp_mesh, ... % 'source_mask', signal_mask, ...
                    'grad', grad_ref, ...
                    'extend_plot', add_to_prev_plot, ...
                    'display_unit', 'Gain/Loss (%)');

            case {'cross_sections'}
                plot_source_slice_single_sensor_axis(signal_gain, source_location, ...
                    'display_unit', 'Gain/Loss (%)', ...
                    'flip_colormap', false ...
                    );
        end
                
    % =========================================================
    % SIGNAL LOSS
    % =========================================================
    case 'signal_loss'
    
        signal_loss = compute_signal_loss( ...
            lf_ref, lf_test);
    
        plot_forward_model_metric(signal_loss, src_surf, source_location, ...
            'surface_type', surface_type, ...
            'plot_type', plot_type, ...
            'display_mesh', disp_mesh, ...
            'context_mesh', scalp_mesh, ...
            'display_unit', 'Gain/Loss (dB)', ...
            'title', sprintf('Signal Loss: %s vs %s', ...
                forward_model_ref, forward_model_test));

    % =========================================================
    % TOTAL INFORMATION CAPACITY
    % =========================================================
    case 'info_capacity'

        % Leadfields
        L_ref  = double(lf_ref);
        L_test = double(lf_test);

        % Stack three dipole orientations as independent source components
        nOri = 1;
        if ~strcmp(source_region, 'cortex') && strcmp(source_orientation, 'xyz')
            assert(size(L_ref,3) == 3 && size(L_test,3) == 3, ...
                'Expected three dipole orientations for xyz.');

            L_ref  = reshape(L_ref, size(L_ref,1), []);
            L_test = reshape(L_test, size(L_test,1), []);
            nOri = 3;
        end

        assert(size(L_ref,2) == size(L_test,2), ...
            'Leadfields must contain identical source columns.');
        
        % Calculate how many additional sensors are in the expanded array
        % (if any)
        n_ref   = size(L_ref,1);
        n_test  = size(L_test,1);
        n_added = n_test - n_ref;

        % Calibrate mean reference source SNR to 1 per location
        source_power_ref = sum(L_ref.^2, 1);
        scale = 1 / (nOri * mean(source_power_ref));
        
        fprintf('Mean reference source SNR: %.4f\n', nOri * mean(scale * source_power_ref));
        
        % Information capacity
        A_ref = scale * (L_ref * L_ref');
        A_test = scale * (L_test * L_test');
        
        lambda_ref = max(real(eig((A_ref + A_ref') / 2)), 0);
        lambda_test = max(real(eig((A_test + A_test') / 2)), 0);
        
        I_ref = 0.5 * sum(log2(1 + lambda_ref));
        I_test = 0.5 * sum(log2(1 + lambda_test));

        % Information gain
        I_gain = I_test - I_ref;
        I_gain_pct = 100 * I_gain / I_ref;

        if n_added > 0
            I_gain_per_sensor = I_gain / n_added;
        else
            I_gain_per_sensor = NaN;
        end

        % Results
        fprintf('\n--- Total Information Capacity ---\n');
        fprintf('Source region:             %s\n', source_region);
        fprintf('Source orientation:        %s\n', source_orientation);
        fprintf('Sensor axis:               %s\n', sensor_axis_test);
        fprintf('Reference:                 %s / %s\n', ...
            forward_model_ref, sensor_config_ref);
        fprintf('Test:                      %s / %s\n', ...
            forward_model_test, sensor_config_test);
        fprintf('Reference sensors:         %d\n', n_ref);
        fprintf('Test sensors:              %d\n', n_test);
        fprintf('Additional sensors:        %d\n', n_added);
        fprintf('Reference capacity:        %.2f bits/sample\n', I_ref);
        fprintf('Test capacity:             %.2f bits/sample\n', I_test);
        fprintf('Information gain:          %.2f bits/sample\n', I_gain);
        fprintf('Relative improvement:      %.2f %%\n', I_gain_pct);
        fprintf('Gain per added sensor:     %.4f bits/sample\n', ...
            I_gain_per_sensor);


end


% =========================================================
% RADIAL VS TANGENTIAL SENSOR COMPARISON
% =========================================================

if compare_sensor_axes

    assert(strcmp(source_orientation,'xyz') || strcmp(source_region,'cortex'), ...
        'Sensor-axis comparison requires xyz source orientations.');

    switch metric_type

        % =========================================================
        % RDM / MAG
        % =========================================================
        case {'rdm','mag'}

            if strcmp(source_region,'cortex')
                [RDM_R, MAG_R] = compute_rdm_mag_single_sensor_axis( ...
                    lf_ref_R, lf_test_R);
                [RDM_T, MAG_T] = compute_rdm_mag_single_sensor_axis( ...
                    lf_ref_T, lf_test_T);
            else
                [RDM_R, MAG_R] = compute_stacked_rdm_mag( ...
                    lf_ref_R, lf_test_R, source_orientation);
                [RDM_T, MAG_T] = compute_stacked_rdm_mag( ...
                    lf_ref_T, lf_test_T, source_orientation);
            end

            if strcmp(metric_type,'rdm')
                metric_R = RDM_R;
                metric_T = RDM_T;
            else
                metric_R = abs(MAG_R);
                metric_T = abs(MAG_T);
            end

            % Source-wise radial vs tangential discrepancy
            metric_R = metric_R(:);
            metric_T = metric_T(:);

            delta_TR = metric_T - metric_R;
            valid = isfinite(delta_TR);

            fprintf('\n%s vs %s | %s\n', ...
                upper(forward_model_test), upper(forward_model_ref), ...
                upper(metric_type));

            fprintf('Median radial discrepancy: %.3f\n', ...
                median(metric_R(valid)));
            fprintf('Median tangential discrepancy: %.3f\n', ...
                median(metric_T(valid)));
            fprintf('Median T - R difference: %.3f\n', ...
                median(delta_TR(valid)));
            fprintf('Sources with greater tangential discrepancy: %.1f%%\n', ...
                100 * mean(delta_TR(valid) > 0));

        % =========================================================
        % INFORMATION CAPACITY
        % =========================================================
        case 'info_capacity'

            % Leadfields
            L_ref_R  = double(lf_ref_R);
            L_test_R = double(lf_test_R);
            L_ref_T  = double(lf_ref_T);
            L_test_T = double(lf_test_T);

            % Stack xyz dipole orientations
            nOri = size(L_ref_R,3);

            assert(all([size(L_test_R,3), size(L_ref_T,3), ...
                        size(L_test_T,3)] == nOri), ...
                'Source orientation dimensions must match.');

            L_ref_R  = reshape(L_ref_R, size(L_ref_R,1), []);
            L_test_R = reshape(L_test_R, size(L_test_R,1), []);
            L_ref_T  = reshape(L_ref_T, size(L_ref_T,1), []);
            L_test_T = reshape(L_test_T, size(L_test_T,1), []);

            assert(isequal(size(L_ref_R,2),size(L_test_R,2), ...
                           size(L_ref_T,2),size(L_test_T,2)), ...
                'Leadfields must contain identical source components.');

            % Calibrate mean radial reference source SNR to 1 per location
            source_power_ref = sum(L_ref_R.^2,1);
            scale = 1 / (nOri * mean(source_power_ref));

            % Radial information capacity
            A_ref_R  = scale * (L_ref_R * L_ref_R');
            A_test_R = scale * (L_test_R * L_test_R');

            lambda_ref_R  = max(real(eig((A_ref_R + A_ref_R')/2)),0);
            lambda_test_R = max(real(eig((A_test_R + A_test_R')/2)),0);

            I_ref_R  = 0.5 * sum(log2(1 + lambda_ref_R));
            I_test_R = 0.5 * sum(log2(1 + lambda_test_R));

            % Tangential information capacity
            A_ref_T  = (q2/noise_var) * (L_ref_T * L_ref_T');
            A_test_T = (q2/noise_var) * (L_test_T * L_test_T');

            lambda_ref_T  = max(real(eig((A_ref_T + A_ref_T')/2)),0);
            lambda_test_T = max(real(eig((A_test_T + A_test_T')/2)),0);

            I_ref_T  = 0.5 * sum(log2(1 + lambda_ref_T));
            I_test_T = 0.5 * sum(log2(1 + lambda_test_T));

            % Information gain
            I_gain_R = I_test_R - I_ref_R;
            I_gain_T = I_test_T - I_ref_T;

            I_gain_pct_R = 100 * I_gain_R / I_ref_R;
            I_gain_pct_T = 100 * I_gain_T / I_ref_T;

            delta_gain_pct = I_gain_pct_T - I_gain_pct_R;

            % Results
            fprintf('\n%s vs %s | INFORMATION CAPACITY\n', ...
                upper(sensor_config_test), upper(sensor_config_ref));

            fprintf('Radial capacity:      %.2f -> %.2f bits/sample\n', ...
                I_ref_R, I_test_R);
            fprintf('Tangential capacity:  %.2f -> %.2f bits/sample\n', ...
                I_ref_T, I_test_T);

            fprintf('Radial information gain:      %.2f bits/sample (%.2f%%)\n', ...
                I_gain_R, I_gain_pct_R);
            fprintf('Tangential information gain:  %.2f bits/sample (%.2f%%)\n', ...
                I_gain_T, I_gain_pct_T);
            fprintf('Difference T - R:             %.2f percentage points\n', ...
                delta_gain_pct);

        otherwise
            error('Sensor-axis comparison supports only RDM, MAG and info_capacity.');
    end

end


%% Helper functions

% ---------------------------------------------------------------------------
function [grad_out, kept_idx] = apply_conditions(grad, condition_sets)
% Returns the grad and kept indices for a given condition set.
% An empty condition set {} means keep all sensors.

if isempty(condition_sets)
    kept_idx = (1:numel(grad.label))';
    grad_out = grad;
else
    [grad_out, kept_idx] = filter_sensors(grad, condition_sets);
end
end

% ---------------------------------------------------------------------------
function str = describe_conditions(condition_sets, empty_label)
% Builds a human-readable string from a condition set cell array.

if isempty(condition_sets)
    str = empty_label;
    return;
end

set_strs = cell(1, numel(condition_sets));
for s = 1:numel(condition_sets)
    cset      = condition_sets{s};
    n_cond    = numel(cset) / 3;
    cond_strs = cell(1, n_cond);
    for k = 1:n_cond
        cond_strs{k} = sprintf('%s%s%.3f', ...
            upper(cset{(k-1)*3+1}), cset{(k-1)*3+2}, cset{(k-1)*3+3});
    end
    set_strs{s} = ['(' strjoin(cond_strs, ' & ') ')'];
end
str = strjoin(set_strs, ' OR ');
end

% Helper function to subset grad by channel mask
function grad_out = subset_grad(grad_in, chan_mask)
    grad_out          = grad_in;
    grad_out.label    = grad_in.label(chan_mask);
    grad_out.chanpos  = grad_in.chanpos(chan_mask,:);
    grad_out.chanori  = grad_in.chanori(chan_mask,:);
    grad_out.coilpos  = grad_in.coilpos(chan_mask,:);
    grad_out.coilori  = grad_in.coilori(chan_mask,:);
    grad_out.chantype = grad_in.chantype(chan_mask);
    grad_out.chanunit = grad_in.chanunit(chan_mask);
    grad_out.tra      = grad_in.tra(chan_mask, chan_mask);
end
