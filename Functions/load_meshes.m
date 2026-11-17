function [scalp_mesh, outer_skull_mesh, inner_skull_mesh] = load_meshes(bemDir)
% Loads the three BEM surfaces and converts them to metres.

load(fullfile(bemDir, 'icbm152_BEM_template_Fieldtrip.mat'), 'mesh');

raw          = ft_read_headshape(fullfile(bemDir, 'scalp_cleaned.stl'), 'unit', 'mm');
scalp_mesh   = ft_convert_units(mesh_struct(raw.pos, raw.tri, 'mm'), 'm');

outer_skull_mesh = ft_convert_units(mesh_struct(mesh(2).pos, mesh(2).tri, 'mm'), 'm');
inner_skull_mesh = ft_convert_units(mesh_struct(mesh(1).pos, mesh(1).tri, 'mm'), 'm');
end

% ---------------------------------------------------------------------------
function s = mesh_struct(pos, tri, unit)
s.pos  = pos;
s.tri  = tri;
s.unit = unit;
end