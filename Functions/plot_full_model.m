function plot_full_model(scalp_mesh, outer_skull_mesh, inner_skull_mesh, sourcemodel, grad)
% Plots sensors, three BEM surfaces, and source dipoles in one figure.

arrow_scale = 0.002; % metres

figure; hold on;
ft_plot_sens(grad, 'coilshape', 'circle', 'coil', true, 'orientation', true);

patch('Vertices', inner_skull_mesh.pos, 'Faces', inner_skull_mesh.tri, ...
    'FaceColor', 'red',  'FaceAlpha', 0.25, 'EdgeColor', 'none');
patch('Vertices', outer_skull_mesh.pos, 'Faces', outer_skull_mesh.tri, ...
    'FaceColor', 'blue', 'FaceAlpha', 0.18, 'EdgeColor', 'none');
patch('Vertices', scalp_mesh.pos,       'Faces', scalp_mesh.tri, ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');

scatter3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    0.008, 'black', 'filled', 'MarkerFaceAlpha', 0.55, 'MarkerEdgeAlpha', 0.25);
quiver3(sourcemodel.pos(:,1), sourcemodel.pos(:,2), sourcemodel.pos(:,3), ...
    arrow_scale * sourcemodel.ori(:,1), ...
    arrow_scale * sourcemodel.ori(:,2), ...
    arrow_scale * sourcemodel.ori(:,3), ...
    0, 'Color', 'black', 'LineWidth', 0.8, 'MaxHeadSize', 0.8);

daspect([1 1 1]);
camlight; lighting gouraud;
legend({'Inner skull', 'Outer skull', 'NY Head skin volume'});
end
