function fem_write_gmsh(file, mesh, physNames)

% Writes a Gmsh .msh (v2) file with physical groups
% Compatible with ParaView and FEM tools (e.g. DUNEuro)
%
% KEY FEATURE:
%   - Ensures tissue labels are contiguous and zero-based (required by duneuro)
%   - Preserves original labels in PhysicalNames for readability
%
% INPUTS:
%   file       - output filename (.msh will be added if missing)
%   mesh.pos   - Nx3 node coordinates
%   mesh.tet   - (optional) Mx4 tetra connectivity
%   mesh.hex   - (optional) Mx8 hex connectivity
%   mesh.tissue- (optional) Mx1 region labels (any integers)
%   physNames  - (optional) cell array {tag, 'name'}
%
% Example physNames:
%   physNames = {
%       0, 'Scalp';
%       1, 'Skull';
%       2, 'CSF';
%   };

%% --- File handling ---
[~,~,ext] = fileparts(file);
if isempty(ext)
    file = [file '.msh'];
end

fprintf('Writing Gmsh file to:\n%s\n', file);
fprintf('Current MATLAB folder:\n%s\n', pwd);

gmsh = fopen(file, 'wt');
if (gmsh < 0)
    error('File could not be written to')
end

%% --- Mesh format ---
fprintf(gmsh, '$MeshFormat\n');
fprintf(gmsh, '2.2 0 8\n');
fprintf(gmsh, '$EndMeshFormat\n');

%% --- Element type detection ---
if isfield(mesh,'tet')
    elementID = 4;
    elems = mesh.tet;
elseif isfield(mesh,'hex')
    elementID = 5;
    elems = mesh.hex;
else
    error('Mesh must contain tetrahedra (tet) or hexahedra (hex)')
end

nE = size(elems,1);

%% --- Tissue labels ---
if isfield(mesh,'tissue')
    tissue = mesh.tissue(:);
    if length(tissue) ~= nE
        error('mesh.tissue must match number of elements')
    end
else
    tissue = zeros(nE,1);
end

% --- Validate ---
if any(tissue < 0)
    error('Negative tissue labels are invalid');
end

%% --- Normalize to duneuro format (CRITICAL STEP) ---
% Map arbitrary labels → contiguous indices 0..N-1
[originalTags,~,tissue] = unique(tissue);
tissue = tissue - 1;

% originalTags now maps:
% duneuro index i  <->  originalTags(i+1)

%% --- Physical names ---
if nargin < 3 || isempty(physNames)
    physNames = cell(length(originalTags),2);
    for i = 1:length(originalTags)
        physNames{i,1} = i-1;  % zero-based index
        physNames{i,2} = sprintf('Region_%d', originalTags(i));
    end
else
    % Optional: validate provided physNames
    tags = cell2mat(physNames(:,1));
    if any(tags < 0)
        error('PhysicalNames must use zero-based tags for duneuro compatibility');
    end
end

%% --- Write PhysicalNames section ---
% fprintf(gmsh, '$PhysicalNames\n');
% fprintf(gmsh, '%d\n', size(physNames,1));
% 
% for i = 1:size(physNames,1)
%     tag  = physNames{i,1};
%     name = physNames{i,2};
%     fprintf(gmsh, '3 %d "%s"\n', tag, name);
% end
% 
% fprintf(gmsh, '$EndPhysicalNames\n');

%% --- Nodes ---
nN = size(mesh.pos,1);

fprintf(gmsh, '$Nodes\n');
fprintf(gmsh, '%d\n', nN);

for ii = 1:nN
    fprintf(gmsh, '%d %g %g %g\n', ...
        ii, mesh.pos(ii,1), mesh.pos(ii,2), mesh.pos(ii,3));
end

fprintf(gmsh, '$EndNodes\n');

%% --- Elements ---
fprintf(gmsh, '$Elements\n');
fprintf(gmsh, '%d\n', nE);

for ii = 1:nE
    
    switch elementID
        
        case 4 % tetrahedra
            fprintf(gmsh,'%d %d %d %d %d %d %d %d %d\n',...
                ii, elementID, 2, ...
                tissue(ii), ...   % physical group (0-based)
                tissue(ii), ...   % elementary entity
                elems(ii,1), elems(ii,2), ...
                elems(ii,3), elems(ii,4));
            
        case 5 % hexahedra
            fprintf(gmsh,'%d %d %d %d %d %d %d %d %d %d %d %d %d\n',...
                ii, elementID, 2, ...
                tissue(ii), ...
                tissue(ii), ...
                elems(ii,1), elems(ii,2), elems(ii,3), elems(ii,4), ...
                elems(ii,5), elems(ii,6), elems(ii,7), elems(ii,8));
    end
    
end

fprintf(gmsh, '$EndElements\n');

%% --- Close file ---
fclose(gmsh);

end