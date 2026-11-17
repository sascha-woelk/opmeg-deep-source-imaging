function [vol_head, sensor_values] = compute_forward_model(sourcemodel, inner_skull_mesh, grad)
% Builds a single-shell head model and computes the projected leadfield.
% Returns:
%   vol_head      – FieldTrip volume conduction model
%   sensor_values – (n_sensors x n_sources) matrix of predicted sensor signals

cfg        = [];
cfg.method = 'singleshell';
vol_head   = ft_prepare_headmodel(cfg, inner_skull_mesh);

inside = ft_inside_headmodel(sourcemodel.pos, vol_head);
fprintf('Sources outside headmodel: %d\n', sum(~inside));

cfg             = [];
cfg.sourcemodel = sourcemodel;
cfg.headmodel   = vol_head;
cfg.grad        = grad;
cfg.channel     = grad.label;
cfg.reducerank  = 'yes';
fwd = ft_prepare_leadfield(cfg);

n_sensors     = numel(grad.label);
n_sources     = numel(fwd.leadfield);
sensor_values = zeros(n_sensors, n_sources);

for i = 1:n_sources
    if ~isempty(fwd.leadfield{i})
        sensor_values(:, i) = fwd.leadfield{i} * sourcemodel.ori(i, :)';
    end
end
end
