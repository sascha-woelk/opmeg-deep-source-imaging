function plot_mesh_slice_outline(ax, mesh, z0, varargin)
% PLOT_MESH_SLICE_OUTLINE
%
% Plot the intersection of a triangular surface mesh with a horizontal
% z = z0 plane.
%
% INPUTS
%   ax    : axes handle
%   mesh  : FieldTrip-style mesh with fields:
%           mesh.pos [N x 3]   coordinates in metres
%           mesh.tri [M x 3]   triangle connectivity
%   z0    : z coordinate of slice, in metres
%
% OPTIONAL
%   'LineColor' : outline colour
%   'LineWidth' : line width
%
% Example:
%   plot_mesh_slice_outline(gca, inner_skull_mesh, z0);
%
% -------------------------------------------------------------------------

p = inputParser;

addParameter(p,'LineColor',[0.35 0.35 0.35]);
addParameter(p,'LineWidth',1.5);

parse(p,varargin{:});

opt = p.Results;


% -------------------------------------------------------------------------
% Extract mesh
% -------------------------------------------------------------------------

pos = mesh.pos;
tri = mesh.tri;


% -------------------------------------------------------------------------
% Loop over triangles
% -------------------------------------------------------------------------

for t = 1:size(tri,1)

    % Triangle vertices
    p1 = pos(tri(t,1),:);
    p2 = pos(tri(t,2),:);
    p3 = pos(tri(t,3),:);

    z = [p1(3), p2(3), p3(3)];


    % -------------------------------------------------------------
    % Does triangle intersect z = z0?
    % -------------------------------------------------------------

    if all(z > z0) || all(z < z0)
        continue
    end


    % -------------------------------------------------------------
    % Find intersections of triangle edges with plane
    % -------------------------------------------------------------

    edges = [
        1 2
        2 3
        3 1
    ];

    pts = zeros(0,3);

    P = [p1; p2; p3];

    for e = 1:3

        a = edges(e,1);
        b = edges(e,2);

        za = P(a,3);
        zb = P(b,3);

        % Edge lies exactly in plane
        if za == z0 && zb == z0

            pts = [pts; P(a,:); P(b,:)];

        % One endpoint exactly on plane
        elseif za == z0

            pts = [pts; P(a,:)];

        elseif zb == z0

            pts = [pts; P(b,:)]

        % Edge crosses plane
        elseif (za < z0 && zb > z0) || ...
               (za > z0 && zb < z0)

            lambda = (z0-za)/(zb-za);

            p = P(a,:) + lambda*(P(b,:)-P(a,:));

            pts = [pts; p];

        end

    end


    % -------------------------------------------------------------
    % Remove duplicate intersection points
    % -------------------------------------------------------------

    if size(pts,1) < 2
        continue
    end

    pts = unique(round(pts,10),'rows');


    % -------------------------------------------------------------
    % A normal triangle/plane intersection gives two points
    % -------------------------------------------------------------

    if size(pts,1) >= 2

        % We only need the first two unique points
        pA = pts(1,:);
        pB = pts(2,:);

        % % Convert metres -> millimetres for plotting
        x = [pA(1), pB(1)];
        y = [pA(2), pB(2)];

        line(ax,...
            x,...
            y,...
            'Color',opt.LineColor,...
            'LineWidth',opt.LineWidth,...
            'HandleVisibility','off');

    end

end

end