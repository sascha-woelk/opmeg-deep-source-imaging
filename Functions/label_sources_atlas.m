function source_labels = label_sources_atlas(sourcemodel, atlas_file)
% Maps each dipole position to an AAL atlas region label.
% Returns a cell array of strings, one per dipole.

atlas = ft_read_atlas(atlas_file);
atlas = ft_convert_units(atlas, 'm');

n             = size(sourcemodel.pos, 1);
source_labels = cell(n, 1);
T_inv         = inv(atlas.transform);

fprintf('Mapping %d dipoles to atlas voxels...\n', n);
for i = 1:n
    vox = round(T_inv * [sourcemodel.pos(i, :), 1]');
    iv = vox(1);  jv = vox(2);  kv = vox(3);

    if iv >= 1 && iv <= atlas.dim(1) && ...
       jv >= 1 && jv <= atlas.dim(2) && ...
       kv >= 1 && kv <= atlas.dim(3)
        idx = atlas.tissue(iv, jv, kv);
        if idx > 0
            source_labels{i} = atlas.tissuelabel{idx};
        else
            source_labels{i} = 'Outside_Brain_Mask';
        end
    else
        source_labels{i} = 'Outside_Atlas_Bounds';
    end
end
end
