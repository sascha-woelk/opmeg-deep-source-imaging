function surface_mesh = load_nyhead_graymatter_surface(nyheadDir)
% LOAD_NYHEAD_GRAYMATTER_SURFACE
% Load the NY Head gray-matter surface (left hemisphere) as a mesh struct.
%
% Output:
%   surface_mesh.pos  - [Nv x 3] vertices in mm
%   surface_mesh.tri  - [Nf x 3] faces
%   surface_mesh.unit - 'mm'

load(fullfile(nyheadDir,'nyhead_dilate_extrafine_scirun_db_relabeled.mat'))

nodes  = double(scirunfield.node);
cells  = double(scirunfield.cell);
fields = double(scirunfield.field);

if size(nodes,1)==3 && size(nodes,2)>3,   nodes  = nodes.';  end
if size(cells,1)==4 && size(cells,2)>4,   cells  = cells.';  end
if size(fields,1)==1 && size(fields,2)>1, fields = fields.'; end

% gm_tets      = cells(fields == 2, :);
gray_labels = [1, 2];  % gray + white matter
gm_tets     = cells(ismember(fields, gray_labels), :);
TR           = triangulation(gm_tets, nodes);
[gm_F, gm_V] = freeBoundary(TR);

% Left hemisphere only
keep_v        = gm_V(:,1) <= 0;
keep_f        = all(keep_v(gm_F), 2);
gm_F          = gm_F(keep_f, :);
used_v        = unique(gm_F(:));
remap         = zeros(size(gm_V,1), 1);
remap(used_v) = 1:numel(used_v);
gm_V          = gm_V(used_v, :);    % [Nv x 3] in mm
gm_F          = remap(gm_F);        % [Nf x 3]

surface_mesh.pos  = gm_V;          % mm
surface_mesh.tri  = gm_F;
surface_mesh.unit = 'mm';
end