function fem_write_vtu(file, mesh)
%FEM_WRITE_VTU Write a tetrahedral mesh to VTK XML (.vtu)
%
% INPUTS
%   file       - output filename (.vtu will be added if missing)
%   mesh.pos   - Nx3 node coordinates
%   mesh.tet   - Mx4 tetrahedral connectivity
%   mesh.tissue- Mx1 tissue/material ID for each tetrahedron
%
% The tissue IDs are written as CELL DATA, so ParaView can use them
% with Threshold, Extract Selection, colouring, etc.
%
% Example:
%   mesh.pos    = vert;
%   mesh.tet    = ele;
%   mesh.tissue = tnum;
%
%   fem_write_vtu('nyhead.vtu', mesh);

%% File handling

[~,~,ext] = fileparts(file);

if isempty(ext)
    file = [file '.vtu'];
end

fprintf('Writing VTU file to:\n%s\n', file);

%% Check inputs

if ~isfield(mesh,'pos')
    error('mesh.pos is required');
end

if ~isfield(mesh,'tet')
    error('mesh.tet is required');
end

if ~isfield(mesh,'tissue')
    error('mesh.tissue is required');
end

pos    = mesh.pos;
tet    = mesh.tet;
tissue = mesh.tissue(:);

nPoints = size(pos,1);
nCells  = size(tet,1);

if size(pos,2) ~= 3
    error('mesh.pos must be Nx3');
end

if size(tet,2) ~= 4
    error('mesh.tet must be Mx4');
end

if length(tissue) ~= nCells
    error('mesh.tissue must have one value per tetrahedron');
end

%% VTK uses zero-based node indexing

tet = tet - 1;

%% Open file

fid = fopen(file,'w');

if fid == -1
    error('Could not open file for writing');
end

%% XML header

fprintf(fid, '<?xml version="1.0"?>\n');
fprintf(fid, '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">\n');
fprintf(fid, '  <UnstructuredGrid>\n');
fprintf(fid, '    <Piece NumberOfPoints="%d" NumberOfCells="%d">\n', ...
    nPoints, nCells);

%% ============================================================
%  POINT DATA
%  ============================================================

fprintf(fid, '      <PointData>\n');
fprintf(fid, '      </PointData>\n');

%% ============================================================
%  CELL DATA
%  ============================================================

fprintf(fid, '      <CellData Scalars="TissueID">\n');

fprintf(fid, ...
    '        <DataArray type="Int32" Name="TissueID" format="ascii">\n');

for ii = 1:nCells
    fprintf(fid, '%d ', tissue(ii));
    
    if mod(ii,10) == 0
        fprintf(fid, '\n');
    end
end

fprintf(fid, '\n');
fprintf(fid, '        </DataArray>\n');
fprintf(fid, '      </CellData>\n');

%% ============================================================
%  POINTS
%  ============================================================

fprintf(fid, '      <Points>\n');

fprintf(fid, ...
    '        <DataArray type="Float64" NumberOfComponents="3" format="ascii">\n');

for ii = 1:nPoints
    fprintf(fid, '%.17g %.17g %.17g\n', ...
        pos(ii,1), pos(ii,2), pos(ii,3));
end

fprintf(fid, '        </DataArray>\n');
fprintf(fid, '      </Points>\n');

%% ============================================================
%  CELLS
%  ============================================================

fprintf(fid, '      <Cells>\n');

% Connectivity

fprintf(fid, ...
    '        <DataArray type="Int64" Name="connectivity" format="ascii">\n');

for ii = 1:nCells
    fprintf(fid, '%d %d %d %d\n', ...
        tet(ii,1), tet(ii,2), tet(ii,3), tet(ii,4));
end

fprintf(fid, '        </DataArray>\n');

% Offsets

fprintf(fid, ...
    '        <DataArray type="Int64" Name="offsets" format="ascii">\n');

for ii = 1:nCells
    fprintf(fid, '%d ', 4*ii);
    
    if mod(ii,10) == 0
        fprintf(fid, '\n');
    end
end

fprintf(fid, '\n');
fprintf(fid, '        </DataArray>\n');

% VTK cell type
% 10 = tetrahedron

fprintf(fid, ...
    '        <DataArray type="UInt8" Name="types" format="ascii">\n');

for ii = 1:nCells
    fprintf(fid, '10 ');
    
    if mod(ii,20) == 0
        fprintf(fid, '\n');
    end
end

fprintf(fid, '\n');
fprintf(fid, '        </DataArray>\n');

fprintf(fid, '      </Cells>\n');

%% Close XML

fprintf(fid, '    </Piece>\n');
fprintf(fid, '  </UnstructuredGrid>\n');
fprintf(fid, '</VTKFile>\n');

%% Close file

fclose(fid);

fprintf('Successfully wrote %d points and %d tetrahedra.\n', ...
    nPoints, nCells);

end