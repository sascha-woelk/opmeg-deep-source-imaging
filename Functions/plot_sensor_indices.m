function plot_sensor_indices(scalp_mesh, grad)
% Plots the sensor array overlaid on the scalp, labelling each radial channel
% with its index number.

figure; hold on;
ft_plot_mesh(scalp_mesh, 'facecolor', [0.9 0.7 0.6], 'edgecolor', 'none', 'facealpha', 1);
camlight; lighting gouraud;
ft_plot_sens(grad, 'coilshape', 'sphere', 'coil', false, 'orientation', false);
daspect([1 1 1]);

radial_idx = find(endsWith(grad.label, 'R'));
pos        = grad.chanpos(radial_idx, :);
offset     = 0.01; % metres

for i = 1:numel(radial_idx)
    dir       = pos(i,:) ./ norm(pos(i,:));
    label_pos = pos(i,:) + offset * dir;
    text(label_pos(1), label_pos(2), label_pos(3), ...
        sprintf('%d', radial_idx(i)), ...
        'FontSize', 8, 'Color', 'k', 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
end
