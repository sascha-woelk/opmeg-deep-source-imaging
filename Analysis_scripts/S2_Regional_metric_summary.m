%% Anatomically restricted regional SNR summary
% Workspace variables:
%   atlasDir, source_region ('cortex'|'subcortex'|'cerebellum'),
%   source_location (N x 3, metres), snr_delta (N x 1, dB)
% FieldTrip and Image Processing Toolbox required.
%
% Assignment priority:
%   subcortex: Melbourne S2 direct -> Melbourne NN -> CerebrA direct -> CerebrA NN
%   cortex/cerebellum: CerebrA direct -> CerebrA NN
% In ALL cases CerebrA is restricted to the selected anatomical compartment.
% A source is assigned at most once, with its original index and metric preserved.
%
% IMPORTANT: NY Head -> Melbourne registration is not yet verified. An identity
% transform below is NOT evidence of correct atlas alignment.

%% 1. Settings and input validation
source_region = lower(strtrim(string(source_region)));
assert(isscalar(source_region) && ismember(source_region, ...
    ["cortex","subcortex","cerebellum"]), ...
    'source_region must be cortex, subcortex or cerebellum.');

maxCerebrADistance_mm   = 5;
maxMelbourneDistance_mm = 5;
coordScale = 1000;          % source_location: metres -> mm
nyToMelbourne = eye(4);    % PROVISIONAL: verify registration independently

analysis_metric = double(snr_delta(:));
source_mni = double(source_location) * coordScale;
nSources = size(source_mni,1);
assert(size(source_mni,2)==3 && numel(analysis_metric)==nSources, ...
    'source_location must be N x 3 and snr_delta must have N values.');
assert(all(isfinite(source_mni(:))), 'Non-finite source coordinates found.');

%% 2. Load CerebrA (used for all source spaces)
cerFile = fullfile(atlasDir, ...
    'tpl-MNI152NLin2009cSym_res-1_atlas-CerebrA_dseg.nii');
cerLabelFile = fullfile(atlasDir, ...
    'tpl-MNI152NLin2009cSym_atlas-CerebA_dseg.tsv');
assert(isfile(cerFile) && isfile(cerLabelFile), ...
    'Missing CerebrA NIfTI or TSV file.');
cer = ft_read_atlas(cerFile);
lt = readtable(cerLabelFile,'FileType','text', ...
    'Delimiter','\t','VariableNamingRule','preserve');
cerIDs = double(lt.('label')); cerIDs = cerIDs(:);
cerNames = strtrim(string(lt.('name'))); cerNames = cerNames(:);
cerHemis = upper(strtrim(string(lt.('hemi')))); cerHemis = cerHemis(:);
assert(numel(unique(cerIDs))==numel(cerIDs), 'Duplicate CerebrA IDs.');
assert(isempty(setdiff(unique(double(cer.tissue(cer.tissue>0))),cerIDs)), ...
    'CerebrA voxel ID missing from TSV.');

%% 3. Restrict CerebrA to anatomically eligible LEFT labels
% An explicit whitelist is used instead of broad text exclusions.
switch source_region
    case "cortex"
        allowedNames = [
            "Lateral Orbitofrontal"; "Medial Orbitofrontal";
            "Pars Orbitalis"; "Pars Triangularis"; "Pars Opercularis";
            "Rostral Middle Frontal"; "Caudal Middle Frontal";
            "Superior Frontal"; "Frontal Pole";
            "Precentral"; "Paracentral";
            "Superior Temporal"; "Middle Temporal"; "Inferior temporal";
            "Temporal Pole"; "Transverse Temporal";
            "Fusiform"; "Entorhinal"; "Parahippocampal";
            "Inferior Parietal"; "Superior Parietal";
            "Supramarginal"; "Precuneus"; "Postcentral";
            "Lateral Occipital"; "Cuneus"; "Pericalcarine"; "Lingual";
            "Rostral Anterior Cingulate"; "Caudal Anterior Cingulate";
            "Posterior Cingulate"; "Isthmus Cingulate";
            "Insula"; "Bankssts"; "Banks of Superior Temporal Sulcus"
        ];
    case "cerebellum"
        allowedNames = [
            "Cerebellum Gray Matter";
            "Vermal lobules I-V";
            "Vermal lobules VI-VII";
            "Vermal lobules VIII-X"
        ];
    case "subcortex"
        allowedNames = [
            "Thalamus"; "Caudate"; "Putamen"; "Pallidum";
            "Hippocampus"; "Amygdala"; "Accumbens";
            "Accumbens Area"; "Ventral Diencephalon"; "Basal Forebrain"
        ];
end

presentAllowed = ismember(lower(cerNames),lower(allowedNames));
eligibleCerIDs = cerIDs(presentAllowed & cerHemis=="L");
assert(~isempty(eligibleCerIDs), 'No eligible CerebrA left-hemisphere labels.');
fprintf('\nSource space: %s; eligible CerebrA LH regions: %d\n', ...
    source_region,numel(eligibleCerIDs));

%% 4. Melbourne S2: used ONLY when analysing subcortex
useMelDirect = false(nSources,1);
melNearestFlag = false(nSources,1);
melNearestDistance = nan(nSources,1);
useMel = false(nSources,1);
melID = zeros(nSources,1);
melLookup = zeros(nSources,1);
melNames = strings(0,1);

if source_region == "subcortex"
    melDir7T = fullfile(atlasDir,'Tian2020MSA','7T');
    melFile = fullfile(melDir7T,'Tian_Subcortex_S4_7T.nii.gz');
    melLabelFile = fullfile(melDir7T, '7T-label.xlsx');
    assert(isfile(melFile) && isfile(melLabelFile), ...
        'Missing Melbourne S2 NIfTI or TXT label file.');
    mel = ft_read_atlas(melFile);
    % Read 7T S2 labels from Excel
    rawLabels = readcell(melLabelFile, 'Sheet', 'S4');
    
    melIDs   = cell2mat(rawLabels(:,1));
    melNames = strip(string(rawLabels(:,2)));
    
    melIDs   = melIDs(:);
    melNames = melNames(:);
    % 
    % % Verify 34-region mapping
    % assert(numel(melIDs)==34 && ...
    %        isequal(sort(melIDs),(1:34)'), ...
    %        'Expected 34 unique Melbourne 7T S2 labels.');
    
    assert(all(endsWith(lower(melNames),'-lh') | ...
               endsWith(lower(melNames),'-rh')), ...
           'Unexpected Melbourne S2 label format.');
    
    % Verify atlas voxel IDs match the Excel mapping
    atlasIDs = unique(double(mel.tissue(mel.tissue>0)));
    
    assert(isempty(setdiff(atlasIDs,melIDs)), ...
           'Melbourne voxel IDs do not match Excel labels.');
    
    % Left hemisphere only
    melLeftIDs = melIDs(endsWith(lower(melNames),'-lh'));

    melWorld = (nyToMelbourne * [source_mni ones(nSources,1)]')';
    [melID,melInside,melVox] = lookupVoxel(mel,melWorld(:,1:3));

    % Only accept left-sided Melbourne parcels, including for direct lookup.
    useMelDirect = melInside & ismember(melID,melLeftIDs);

    % NN only for unassigned source points lying INSIDE the atlas grid.
    eligibleMelVol = ismember(double(mel.tissue),melLeftIDs);
    [~,melNNLinear] = nearestVoxelIndices(mel,eligibleMelVol);
    needMel = find(~useMelDirect & melInside);
    if ~isempty(needMel)
        lin = sub2ind(size(mel.tissue),melVox(needMel,1), ...
            melVox(needMel,2),melVox(needMel,3));
        candidateLin = melNNLinear(lin);
        candidateID = double(mel.tissue(candidateLin));
        candidateXYZ = voxelWorldCoordinates(mel,candidateLin);
        d = sqrt(sum((melWorld(needMel,1:3)-candidateXYZ).^2,2));
        accept = ismember(candidateID,melLeftIDs) & ...
            d <= maxMelbourneDistance_mm;
        ix = needMel(accept);
        melID(ix) = candidateID(accept);
        melNearestFlag(ix)=true;
        melNearestDistance(ix)=d(accept);
    end
    [melFound,melLookup] = ismember(melID,melIDs);
    useMel = melFound & melID>0 & (useMelDirect | melNearestFlag);
    fprintf('Melbourne direct: %d; NN: %d; total: %d\n', ...
        sum(useMelDirect),sum(melNearestFlag),sum(useMel));
    warning(['Melbourne uses a provisional identity transform. ', ...
        'Verify NY Head/atlas registration before interpreting regions.']);
end

%% 5. CerebrA direct lookup for sources not labelled by Melbourne
[cerID,cerInside,cerVox] = lookupVoxel(cer,source_mni);
% Reject ALL CerebrA voxels outside the selected anatomical compartment,
% including ventricles, white matter, brainstem in cortex/cerebellum, etc.
cerID(~ismember(cerID,eligibleCerIDs)) = 0;
cerID(useMel) = 0;
useCerDirect = ~useMel & cerInside & cerID>0;

%% 6. CerebrA nearest-neighbour fallback (same compartment whitelist)
cerNearestFlag = false(nSources,1);
cerNearestDistance = nan(nSources,1);
eligibleCerVol = ismember(double(cer.tissue),eligibleCerIDs);
[~,cerNNLinear] = nearestVoxelIndices(cer,eligibleCerVol);
needCer = find(~useMel & cerInside & cerID==0);
if ~isempty(needCer)
    lin = sub2ind(size(cer.tissue),cerVox(needCer,1), ...
        cerVox(needCer,2),cerVox(needCer,3));
    candidateLin = cerNNLinear(lin);
    candidateID = double(cer.tissue(candidateLin));
    candidateXYZ = voxelWorldCoordinates(cer,candidateLin);
    d = sqrt(sum((source_mni(needCer,:)-candidateXYZ).^2,2));
    accept = ismember(candidateID,eligibleCerIDs) & ...
        d<=maxCerebrADistance_mm;
    ix = needCer(accept);
    cerID(ix)=candidateID(accept);
    cerNearestFlag(ix)=true;
    cerNearestDistance(ix)=d(accept);
end
useCer = ~useMel & cerID>0;

%% 7. Merge: one source -> at most one anatomical region
region = strings(nSources,1);
hemisphere = strings(nSources,1);
atlasSource = strings(nSources,1);
atlasID = zeros(nSources,1);
nearestFlag = melNearestFlag | cerNearestFlag;
nearestDistance = nan(nSources,1);
nearestDistance(melNearestFlag) = melNearestDistance(melNearestFlag);
nearestDistance(cerNearestFlag) = cerNearestDistance(cerNearestFlag);

[okC,jC] = ismember(cerID(useCer),cerIDs);
assert(all(okC),'CerebrA ID missing from TSV.');
region(useCer)=cerNames(jC);
hemisphere(useCer)=cerHemis(jC);
atlasSource(useCer)="CerebrA";
atlasID(useCer)=cerID(useCer);

if any(useMel)
    region(useMel)=melNames(melLookup(useMel));
    hemisphere(useMel)="L";
    atlasSource(useMel)="Melbourne S2";
    atlasID(useMel)=melID(useMel);
end

sourceAssignments = table((1:nSources)',source_mni(:,1),source_mni(:,2), ...
    source_mni(:,3),atlasSource,atlasID,region,hemisphere, ...
    nearestFlag,nearestDistance,analysis_metric, ...
    'VariableNames',{'SourceID','X_mm','Y_mm','Z_mm','AtlasSource', ...
    'AtlasID','Region','Hemisphere','NearestAssigned', ...
    'NearestDistance_mm','Delta_dB'});

%% 8. Regional SNR summary

valid = region~="" & isfinite(analysis_metric);
T = sourceAssignments(valid,:);

[G,src,names,hemi] = findgroups( ...
    T.AtlasSource,T.Region,T.Hemisphere);

nGroups = numel(names);

nTotal = zeros(nGroups,1);
pctPositive = nan(nGroups,1);
medianPos = nan(nGroups,1);
madPos = nan(nGroups,1);
p90 = nan(nGroups,1);

for g = 1:nGroups

    x = T.Delta_dB(G==g);
    x = x(isfinite(x));
    xp = x(x > 0);

    nTotal(g) = numel(x);

    if nTotal(g) > 0
        pctPositive(g) = 100*numel(xp)/nTotal(g);
        p90(g) = prctile(x,90);
    end

    if ~isempty(xp)
        medianPos(g) = median(xp);
        madPos(g) = mad(xp,1);
    end

end

regionSummary = table( ...
    src,names,hemi, ...
    nTotal,pctPositive,medianPos,madPos,p90, ...
    'VariableNames',{ ...
    'Atlas', ...
    'Region', ...
    'Hemisphere', ...
    'NSourceTotal', ...
    'PercentSourcePositive', ...
    'MedianPositiveDelta_dB', ...
    'MADPositiveDelta_dB', ...
    'P90Delta_dB'});

regionSummary = sortrows( ...
    regionSummary, ...
    {'Atlas','PercentSourcePositive'}, ...
    {'ascend','descend'});

%% 9. Diagnostics and invariants
assert(height(sourceAssignments)==nSources);
assert(isequal(sourceAssignments.SourceID,(1:nSources)'));
assert(isequaln(sourceAssignments.Delta_dB,analysis_metric));
assert(~any(useMel & useCer),'Duplicate cross-atlas assignments found.');
assert(sum(regionSummary.NSourceTotal)==sum(valid), ...
    'Region-summary totals do not match assigned finite-metric sources.');
assert(~any(useCer & ~ismember(cerID,eligibleCerIDs)), ...
    'CerebrA supplied an ineligible anatomical region.');

fprintf('\n--- %s assignment diagnostics ---\n',source_region);
fprintf('Total sources: %d\n',nSources);
fprintf('Melbourne direct: %d; Melbourne NN: %d\n', ...
    sum(useMelDirect),sum(melNearestFlag));
fprintf('CerebrA direct: %d; CerebrA NN: %d\n', ...
    sum(useCerDirect),sum(cerNearestFlag));
fprintf('Assigned: %d (%.2f%%)\n',sum(useMel|useCer), ...
    100*sum(useMel|useCer)/nSources);
fprintf('Unassigned: %d\n',sum(region==""));
fprintf('LH coordinates assigned RH labels (>1 mm from midline): %d\n', ...
    sum(source_mni(:,1)<-1 & hemisphere=="R"));
disp(regionSummary);

%% Hierarchical summary for selected source_region
% Run after creating sourceAssignments.
%
% Outputs:
%   regionSummary
%   hierarchicalSummary
%
% Uses individual Delta_dB values to calculate
% pooled medians and MADs at every anatomical level.

source_region = lower(string(source_region));

T = sourceAssignments( ...
    sourceAssignments.Region ~= "" & ...
    isfinite(sourceAssignments.Delta_dB), :);

%% Define parent regions

switch source_region

    case "cortex"

        parentNames = [
            "Frontal Cortex"
            "Temporal Cortex"
            "Parietal Cortex"
            "Occipital Cortex"
            "Cingulate Cortex"
            "Insular Cortex"
        ];

        regionGroups = {
            ["Lateral Orbitofrontal","Medial Orbitofrontal", ...
             "Pars Orbitalis","Pars Triangularis", ...
             "Pars Opercularis","Rostral Middle Frontal", ...
             "Caudal Middle Frontal","Superior Frontal", ...
             "Precentral","Paracentral"]

            ["Superior Temporal","Middle Temporal", ...
             "Inferior temporal","Transverse Temporal", ...
             "Entorhinal","Parahippocampal","Fusiform"]

            ["Postcentral","Supramarginal", ...
             "Inferior Parietal","Superior Parietal","Precuneus"]

            ["Lingual","Cuneus", ...
             "Lateral Occipital","Pericalcarine"]

            ["Rostral Anterior Cingulate", ...
             "Caudal Anterior Cingulate", ...
             "Posterior Cingulate","Isthmus Cingulate"]

            "Insula"
        };

    % case "subcortex"
    % 
    %     parentNames = [
    %         "Thalamus"
    %         "Nucleus Accumbens"
    %         "Putamen"
    %         "Caudate"
    %         "Globus Pallidus"
    %         "Hippocampus"
    %         "Amygdala"
    %         "Ventral Diencephalon"
    %         "Basal Forebrain"
    %     ];
    % 
    %     regionGroups = {
    %         ["THA-VP-lh","THA-VA-lh", ...
    %          "THA-DA-lh","THA-DP-lh","Thalamus"]
    % 
    %         ["NAc-shell-lh","NAc-core-lh", ...
    %          "Accumbens","Accumbens Area"]
    % 
    %         ["pPUT-lh","aPUT-lh","Putamen"]
    % 
    %         ["pCAU-lh","aCAU-lh","Caudate"]
    % 
    %         ["pGP-lh","aGP-lh","Pallidum"]
    % 
    %         ["HIP-head-lh","HIP-body-lh", ...
    %          "HIP-tail-lh","Hippocampus"]
    % 
    %         ["lAMY-lh","mAMY-lh","Amygdala"]
    % 
    %         "Ventral Diencephalon"
    % 
    %         "Basal Forebrain"
    %     };

    case "subcortex"
    
        parentNames = [
            "Thalamus"
            "Nucleus Accumbens"
            "Putamen"
            "Caudate"
            "Globus Pallidus"
            "Hippocampus"
            "Amygdala"
            "Ventral Diencephalon"
            "Basal Forebrain"
        ];
    
        regionGroups = {
            % Thalamus (9 S4 parcels)
            ["THA-VPl-lh","THA-VPm-lh", ...
             "THA-VAs-lh","THA-VAia-lh","THA-VAip-lh", ...
             "THA-DAl-lh","THA-DAm-lh", ...
             "THA-DPl-lh","THA-DPm-lh", ...
             "Thalamus"]
    
            % Nucleus accumbens (2)
            ["NAc-shell-lh","NAc-core-lh", ...
             "Accumbens","Accumbens Area"]
    
            % Putamen (4)
            ["PUT-DA-lh","PUT-DP-lh", ...
             "PUT-VA-lh","PUT-VP-lh", ...
             "Putamen"]
    
            % Caudate (4)
            ["CAU-DAi-lh","CAU-DAs-lh", ...
             "CAU-VA-lh","pCAU-lh", ...
             "Caudate"]
    
            % Globus pallidus (2)
            ["pGP-lh","aGP-lh","Pallidum"]
    
            % Hippocampus (7)
            ["HIP-head-m1-lh","HIP-head-m2-lh", ...
             "HIP-head-l1-lh","HIP-head-l2-lh", ...
             "HIP-body-m-lh","HIP-body-l-lh", ...
             "HIP-tail-lh","Hippocampus"]
    
            % Amygdala (3)
            ["AMY-CL-lh","AMY-SM-lh", ...
             "lAMY-lh","Amygdala"]
    
            % CerebrA additional regions
            "Ventral Diencephalon"
    
            "Basal Forebrain"
        };

    case "cerebellum"

        parentNames = [
            "Hemispheric Cerebellum"
            "Vermis"
        ];

        regionGroups = {
            "Cerebellum Gray Matter"

            ["Vermal lobules I-V", ...
             "Vermal lobules VI-VII", ...
             "Vermal lobules VIII-X"]
        };

    otherwise
        error('Unknown source_region: %s',source_region);
end

%% Check mapping completeness

% Collect all region names as a single column vector
mappedRegions = strings(0,1);

for k = 1:numel(regionGroups)
    regions = string(regionGroups{k});
    mappedRegions = [mappedRegions; regions(:)];
end

mappedRegions = unique(mappedRegions);
unmapped = setdiff(unique(T.Region),mappedRegions);

assert(isempty(unmapped), ...
    'Unmapped atlas regions: %s', ...
    strjoin(cellstr(unmapped),', '));

%% Construct hierarchical table

hierarchicalSummary = table();

% Overall summary
overall = summariseSources(T, ...
    upper(source_region), "Overall");

hierarchicalSummary = [hierarchicalSummary; overall];

for p = 1:numel(parentNames)

    parent = parentNames(p);
    children = string(regionGroups{p});
    children = children(:);

    % Parent summary from individual source values
    parentMask = ismember(T.Region,children);

    parentRow = summariseSources( ...
        T(parentMask,:),parent,"Parent");

    hierarchicalSummary = ...
        [hierarchicalSummary; parentRow];

    % Fine regions
    for r = 1:numel(children)

        regionName = children(r);

        regionMask = T.Region == regionName;

        if ~any(regionMask)
            continue
        end

        childRow = summariseSources( ...
            T(regionMask,:), ...
            "    " + regionName,"Region");

        hierarchicalSummary = ...
            [hierarchicalSummary; childRow];

    end
end

%% Optional: unassigned sources

unassigned = sourceAssignments( ...
    sourceAssignments.Region == "",:);

if ~isempty(unassigned)

    unassignedRow = summariseSources( ...
        unassigned,"Unassigned","Unassigned");

    hierarchicalSummary = ...
        [hierarchicalSummary; unassignedRow];

end

%% Display

disp(hierarchicalSummary);

%% Export current source_region only

outputFile = fullfile(atlasDir, ...
    "SNR_summary_" + source_region + ".xlsx");

writetable(hierarchicalSummary,outputFile);

fprintf('Saved: %s\n',outputFile);

%% Visualise S4 STL surfaces grouped by parent anatomical region

surfDir = fullfile(nyheadDir, 'visualization', 'surf-S4');
labelFile = fullfile(atlasDir, 'Tian2020MSA', '7T', '7T-label.xlsx');

% Load actual S4 region names
rawLabels = readcell(labelFile, 'Sheet', 'S4');
s4Names = strip(string(rawLabels(:,2)));
s4Names = s4Names(endsWith(lower(s4Names), '-lh'));

assert(numel(s4Names)==31, 'Expected 31 LH S4 parcels.');

% Source coordinates and labels
xyz = [sourceAssignments.X_mm, ...
       sourceAssignments.Y_mm, ...
       sourceAssignments.Z_mm];

sourceLabels = string(sourceAssignments.Region);

nRegions = numel(parentNames);
nParcels = numel(s4Names);

colors = lines(nRegions);

% 1. Assign S4 parcels to parent regions

parcelParent = nan(nParcels,1);
parcelCentroids = nan(nParcels,3);
parcelN = zeros(nParcels,1);

for k = 1:nParcels

    % Find the parent anatomical group
    matches = find(cellfun(@(g) ...
        any(string(g)==s4Names(k)), regionGroups));

    assert(numel(matches)==1, ...
        'S4 parcel %s is missing or duplicated in regionGroups.', ...
        s4Names(k));

    parcelParent(k) = matches;

    % All sources belonging to this S4 parcel
    mask = sourceLabels == s4Names(k) & all(isfinite(xyz),2);

    parcelN(k) = sum(mask);

    if parcelN(k)>0
        parcelCentroids(k,:) = mean(xyz(mask,:),1);
    end
end

% 2. Load all STL surfaces and calculate centroids

stlFiles = dir(fullfile(surfDir,'*.stl'));
nSurfaces = numel(stlFiles);

assert(nSurfaces==62, 'Expected 62 S4 STL files.');

stlMeshes = cell(nSurfaces,1);
stlCentroids = nan(nSurfaces,3);

for k = 1:nSurfaces

    TR = stlread(fullfile(surfDir,stlFiles(k).name));
    stlMeshes{k} = TR;

    V = double(TR.Points);
    F = TR.ConnectivityList;

    A = V(F(:,1),:);
    B = V(F(:,2),:);
    C = V(F(:,3),:);

    triangleAreas = 0.5*vecnorm(cross(B-A,C-A,2),2,2);
    triangleCentres = (A+B+C)/3;

    stlCentroids(k,:) = ...
        sum(triangleCentres.*triangleAreas,1) / sum(triangleAreas);

end

% 3. Match each S4 parcel to a unique STL

% Pairwise Euclidean distances between parcel and STL centroids
D = sqrt(sum( ...
    (reshape(parcelCentroids,nParcels,1,3) - ...
     reshape(stlCentroids,1,nSurfaces,3)).^2, 3));

parcelToSTL = nan(nParcels,1);
matchDistance = nan(nParcels,1);
stlAvailable = true(nSurfaces,1);

% Greedy global nearest-pair matching.
% Ensures no STL is assigned to multiple S4 parcels.
[sortedDistances,order] = sort(D(:),'ascend');

for k = 1:numel(order)

    if ~isfinite(sortedDistances(k))
        break
    end

    [p,s] = ind2sub(size(D),order(k));

    if isnan(parcelToSTL(p)) && stlAvailable(s)

        parcelToSTL(p) = s;
        matchDistance(p) = sortedDistances(k);
        stlAvailable(s) = false;

    end
end

% Mapping diagnostics
stlNames = strings(nParcels,1);

for p = find(~isnan(parcelToSTL))'
    stlNames(p) = string(stlFiles(parcelToSTL(p)).name);
end

matchTable = table( ...
    string(parentNames(parcelParent)), ...
    s4Names,parcelN,stlNames,matchDistance, ...
    'VariableNames', ...
    {'ParentRegion','S4Parcel','NSources','STL','Distance_mm'});

disp(sortrows(matchTable,{'ParentRegion','S4Parcel'}));

fprintf('Matched %d of %d LH S4 parcels\n', ...
    sum(~isnan(parcelToSTL)),nParcels);

if any(parcelN==0)
    warning('%d S4 parcels contain no sources and cannot be centroid-matched.', ...
        sum(parcelN==0));
end

if any(matchDistance>10)
    warning('Some parcel-to-STL centroid distances exceed 10 mm. Inspect matches.');
end

% 4. Plot all STL surfaces

figure('Color','w','Position',[100 100 1200 900]);
hold on;

for s = 1:nSurfaces

    % Default: unmatched STL in grey
    c = [0.75 0.75 0.75];
    alpha = 0.035;

    % Check whether this STL is matched to a LH S4 parcel
    parcel = find(parcelToSTL==s,1);

    if ~isempty(parcel)
        c = colors(parcelParent(parcel),:);
        alpha = 0.12;
    end

    TR = stlMeshes{s};

    % Low-opacity wireframe
    patch('Faces',TR.ConnectivityList, ...
          'Vertices',TR.Points, ...
          'FaceColor','none', ...
          'EdgeColor',c, ...
          'EdgeAlpha',alpha, ...
          'HandleVisibility','off');
end

% 5. Plot all source locations coloured by parent region

for r = 1:nRegions

    children = string(regionGroups{r});

    % Include all sources assigned to this parent region
    % (including CerebrA fallback assignments)
    mask = ismember(sourceLabels,children) & ...
           all(isfinite(xyz),2);

    if ~any(mask)
        continue
    end

    pts = xyz(mask,:);

    scatter3(pts(:,1),pts(:,2),pts(:,3), ...
        16,colors(r,:),'filled', ...
        'MarkerFaceAlpha',0.85, ...
        'DisplayName',sprintf('%s (n=%d)', ...
        parentNames(r),sum(mask)));
end

% 6. Formatting

axis equal;
axis vis3d;
grid off;
view(3);
rotate3d on;

xlabel('X (mm)');
ylabel('Y (mm)');
zlabel('Z (mm)');

title('Melbourne S4: subcortical regions and source locations');

legend('Location','eastoutside','Interpreter','none');

set(gca,'SortMethod','depth');
set(gcf,'Renderer','opengl');

hold off;


%% Local functions

function S = summariseSources(T,name,level)

    x = T.Delta_dB;
    x = x(isfinite(x));

    xp = x(x > 0);

    nTotal = numel(x);
    nPositive = numel(xp);

    pctPositive = NaN;
    medianPos = NaN;
    madPos = NaN;
    p90 = NaN;

    if nTotal > 0
        pctPositive = 100*nPositive/nTotal;
        p90 = prctile(x,90);
    end

    if nPositive > 0
        medianPos = median(xp);
        madPos = mad(xp,1);
    end

    S = table( ...
        string(name),string(level), ...
        nTotal,pctPositive,medianPos,madPos,p90, ...
        'VariableNames',{ ...
        'Region', ...
        'Level', ...
        'NSourceTotal', ...
        'PercentSourcePositive', ...
        'MedianPositiveDelta_dB', ...
        'MADPositiveDelta_dB', ...
        'P90Delta_dB'});
end

function [ids,inside,idx] = lookupVoxel(atlas,xyz)
    n=size(xyz,1);
    q=(atlas.transform\[xyz ones(n,1)]')';
    idx=round(q(:,1:3));
    dims=size(atlas.tissue);
    inside=all(isfinite(idx),2) & all(idx>=1,2) & ...
        idx(:,1)<=dims(1) & idx(:,2)<=dims(2) & idx(:,3)<=dims(3);
    ids=zeros(n,1);
    rows=find(inside);
    if ~isempty(rows)
        lin=sub2ind(dims,idx(rows,1),idx(rows,2),idx(rows,3));
        ids(rows)=double(atlas.tissue(lin));
    end
end

function [distanceMap,nearestLinear] = nearestVoxelIndices(atlas,eligible)
    A=atlas.transform(1:3,1:3);
    spacing=vecnorm(A,2,1);
    assert(max(spacing)-min(spacing)<1e-6 && ...
        norm(A'*A-diag(diag(A'*A)),'fro')<1e-6, ...
        'NN search requires an orthogonal isotropic voxel grid.');
    assert(any(eligible(:)),'No eligible voxels for NN search.');
    [distanceMap,nearestLinear]=bwdist(eligible);
end

function xyz=voxelWorldCoordinates(atlas,linearIndices)
    [i,j,k]=ind2sub(size(atlas.tissue),linearIndices);
    world=(atlas.transform*[double(i(:)) double(j(:)) ...
        double(k(:)) ones(numel(i),1)]')';
    xyz=world(:,1:3);
end
