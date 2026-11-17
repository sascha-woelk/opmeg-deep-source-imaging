function meshwriter_msh(nodes,cells,fields,targetfilename)

% global parameters
orderingfromzero = 0;

% open file for writing
targetfilename = strcat(targetfilename, '.msh');
MeshFileID = fopen(targetfilename, 'w');

% load data
% cells = mesh.hex;
% nodes = mesh.pnt;
% fields = mesh.tissue;
cells_size = size(cells);
nodes_size = size(nodes);
fields_size = size(fields);

% reformat matrices to have elements/nodes ordered by row
if(fields_size(2) > fields_size(1))
    fields = fields';
end

if(cells_size(2) > cells_size(1))
    cells = cells';
end

if(nodes_size(2) > nodes_size(1))
    nodes = nodes';
end

% update size vectors
cells_size = size(cells);
nodes_size = size(nodes);
fields_size = size(fields);

% adapt numbering of vertices in cells to numbering within the file
if(orderingfromzero == 0)
    if(find(cells==0) ~=0)
        cells = cells + 1;
    else
        cells = cells;
    end
end
if(orderingfromzero == 1)
    if(find(cells==0) ~=0)
        cells = cells - 1;
    else
        cells = cells;
    end
end    

node_numbering_begin = 1;
node_numbering_end = nodes_size(1);

if(orderingfromzero == 1)
    node_numbering_begin = 0;
    node_numbering_end = nodes_size(1) -1;
end

% find out type of element and set eltype to the corresponding gmesh
% elm-type
eltype = 0;
switch cells_size(2)
    case 4
        eltype = 4;
    case 8
        eltype = 5;
    otherwise
        error('Element type not implemented!');
end

% set string output pattern for element output
outputstringpattern = '';
switch eltype
    case 4
        outputstringpattern = '%.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f\n';
    case 5
        outputstringpattern = '%.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f %.0f\n';
end

% write the .msh file
% standard header
fprintf(MeshFileID, '$MeshFormat\n');
fprintf(MeshFileID, '2.2 0 8\n');
fprintf(MeshFileID, '$EndMeshFormat\n');

% write the nodes
fprintf(MeshFileID, '$Nodes\n');
fprintf(MeshFileID, '%.0f\n', nodes_size(1));
fprintf(MeshFileID, '%.0f %.5f %.5f %.5f\n', [[node_numbering_begin:node_numbering_end]',nodes]');
fprintf(MeshFileID, '$EndNodes\n');

% write the elements
fprintf(MeshFileID, '$Elements\n');
fprintf(MeshFileID, '%.0f\n', cells_size(1));
fprintf(MeshFileID, outputstringpattern, [[0:(cells_size(1)-1)]', eltype*ones(cells_size(1),1), ones(cells_size(1),1), fields, cells]');
fprintf(MeshFileID, '\n$EndElements');