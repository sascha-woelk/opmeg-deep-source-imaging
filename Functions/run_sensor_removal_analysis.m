function source_report = run_sensor_removal_analysis(grad, sensor_values, ...
    sourcemodel, scalp_mesh, source_labels, conditions_A, conditions_B, loss_threshold)
% Compares two sensor arrangements A and B and reports the sensitivity loss.
%
% Loss is defined as:  (rms_A - rms_B) / rms_A  * 100
% so it reflects how much signal arrangement B loses relative to A.
%
% Inputs:
%   grad            – full grad structure (metres)
%   sensor_values   – (n_sensors x n_sources) leadfield projections, full array
%   sourcemodel     – FieldTrip sourcemodel (metres)
%   scalp_mesh      – scalp surface for background rendering
%   source_labels   – cell array of AAL labels, one per source
%   conditions_A    – condition sets for arrangement A (reference)
%                     pass {} to use the full sensor array
%   conditions_B    – condition sets for arrangement B (comparison)
%                     pass {} to use the full sensor array
%   loss_threshold  – percent loss above which a source is flagged (e.g. 25)
%
% Output:
%   source_report  – table: Index, Label, RMS_A, RMS_B, Loss_Pct
%
% Examples:
%   % Full array vs no-face
%   run_sensor_removal_analysis(grad, sv, sm, scalp, labels, ...
%       {}, {{'y','>',0}}, 25)
%
%   % No-face vs no-face-no-neck
%   run_sensor_removal_analysis(grad, sv, sm, scalp, labels, ...
%       {{'y','>',0}}, {{'y','>',0},{'z','<',-0.05}}, 25)
%
%   % Two custom arrangements
%   run_sensor_removal_analysis(grad, sv, sm, scalp, labels, ...
%       {{'x','>',0}}, {{'x','<',0}}, 25)

%% Apply conditions to get each arrangement
[grad_A, kept_A] = apply_conditions(grad, conditions_A);
[grad_B, kept_B] = apply_conditions(grad, conditions_B);

label_A = describe_conditions(conditions_A, 'Full array');
label_B = describe_conditions(conditions_B, 'Full array');

fprintf('\nArrangement A: %s  (%d sensors)\n', label_A, numel(grad_A.label));
fprintf('Arrangement B: %s  (%d sensors)\n',  label_B, numel(grad_B.label));

%% Sensitivity and loss
rms_A    = sqrt(sum(sensor_values(kept_A, :).^2, 1));
rms_B    = sqrt(sum(sensor_values(kept_B, :).^2, 1));
loss_pct = ((rms_A - rms_B) ./ rms_A) * 100;

%% Report table
n             = size(sourcemodel.pos, 1);
source_report = table((1:n)', source_labels, rms_A', rms_B', loss_pct', ...
    'VariableNames', {'Index','Label','RMS_A','RMS_B','Loss_Pct'});

%% Sensor array comparison plot
figure;
subplot(1, 2, 1); hold on;
ft_plot_mesh(scalp_mesh, 'facecolor', [0.9 0.7 0.6], 'edgecolor', 'none', 'facealpha', 0.4);
ft_plot_sens(grad_A, 'coilshape', 'sphere', 'coil', false, 'orientation', false);
camlight; lighting gouraud; daspect([1 1 1]);
title(sprintf('Arrangement A — %d sensors\n%s', numel(grad_A.label), label_A));

subplot(1, 2, 2); hold on;
ft_plot_mesh(scalp_mesh, 'facecolor', [0.9 0.7 0.6], 'edgecolor', 'none', 'facealpha', 0.4);
ft_plot_sens(grad_B, 'coilshape', 'sphere', 'coil', false, 'orientation', false);
camlight; lighting gouraud; daspect([1 1 1]);
title(sprintf('Arrangement B — %d sensors\n%s', numel(grad_B.label), label_B));
sgtitle('Sensor arrangement comparison');

%% Side-by-side sensitivity maps
figure;
subplot(1, 2, 1); hold on;
scatter3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    25, rms_A, 'filled');
title(sprintf('RMS sensitivity — A\n%s', label_A));
colormap(jet); colorbar; daspect([1 1 1]);

subplot(1, 2, 2); hold on;
scatter3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    25, rms_B, 'filled');
title(sprintf('RMS sensitivity — B\n%s', label_B));
colormap(jet); colorbar; daspect([1 1 1]);

%% Loss map
figure;
subplot(1, 2, 1); hold on;
scatter3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    25, loss_pct, 'filled');
title('% Sensitivity Loss (A → B)');
colormap(hot); colorbar; daspect([1 1 1]);
ylabel(colorbar, 'Loss %');

subplot(1, 2, 2); hold on;
% Show only sources above threshold
affected_idx = find(loss_pct > loss_threshold);
scatter3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    5, [0.8 0.8 0.8], 'filled', 'MarkerFaceAlpha', 0.3);
scatter3(sourcemodel.pos(affected_idx,1), sourcemodel.pos(affected_idx,2), ...
         sourcemodel.pos(affected_idx,3), ...
    30, loss_pct(affected_idx), 'filled');
colormap(hot); colorbar; daspect([1 1 1]);
ylabel(colorbar, 'Loss %');
title(sprintf('Sources with >%d%% Loss', loss_threshold));
sgtitle(sprintf('A: %s   →   B: %s', label_A, label_B));

%% Atlas labels for highly affected sources
affected_table = source_report(affected_idx, :);
unique_areas   = unique(affected_table.Label);

fprintf('%d dipoles with >%d%% loss.\nAffected areas:\n', ...
    numel(affected_idx), loss_threshold);
disp(unique_areas);

%% Atlas-labelled brain map
figure; hold on;
ft_plot_mesh(scalp_mesh, 'facecolor', [0.9 0.7 0.6], 'edgecolor', 'none', 'facealpha', 0.1);
scatter3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    5, [0.8 0.8 0.8], 'filled', 'MarkerFaceAlpha', 0.3);
scatter3(sourcemodel.pos(affected_idx,1), sourcemodel.pos(affected_idx,2), ...
         sourcemodel.pos(affected_idx,3), ...
    30, source_report.Loss_Pct(affected_idx), 'filled');
colormap(hot); colorbar; daspect([1 1 1]);
ylabel(colorbar, '% Sensitivity Loss');

for i = 1:numel(unique_areas)
    area_name = unique_areas{i};
    if contains(area_name, 'Outside'), continue; end
    area_rows      = affected_table(strcmp(affected_table.Label, area_name), :);
    [~, local_idx] = max(area_rows.Loss_Pct);
    pos            = sourcemodel.pos(area_rows.Index(local_idx), :);
    text(pos(1), pos(2), pos(3), area_name, ...
        'FontSize', 9, 'FontWeight', 'bold', 'Color', 'b', ...
        'BackgroundColor', 'w', 'Margin', 1);
end

title(sprintf('Sources with >%d%% Loss  (A → B)', loss_threshold));
camlight; lighting gouraud;
end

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
