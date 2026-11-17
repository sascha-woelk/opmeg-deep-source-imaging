%% BEM skull-conductivity sensitivity -- whole-head triaxial array
% Run AFTER MAIN_compare_forward_models_NEW.m (do not clear workspace).
%
% Reference: existing HBF BEM lead fields at skull conductivity 0.008 S/m.
% Tests: skull conductivities 0.004 and 0.020 S/m (same BEM geometry).
%
% Methods match the FEM eye-conductivity sensitivity analysis:
%   Cortex: fixed-orientation dipoles, single-axis RDM/MAG.
%   Subcortex/cerebellum: stacked XYZ dipoles, one result per location.
%   Sensors: all channels in the whole-head triaxial array.
%
% Outputs:
%   skull_results -- per-source/location RDM and signed MAG (%)
%   skull_summary -- median and 99th percentile of RDM and |MAG%|
%
% Requires sensor_values_bem, grad, sourcemodel, cortex_mask,
% idx_x/y/z, idx_x_c/y_c/z_c, bnd, all_sources,
% compute_rdm_mag_single_sensor_axis, and compute_stacked_rdm_mag.

%% Configuration

ref_value = 0.008;
skull_values = [0.004, 0.020];
regions = {'Cortex', 'Subcortex', 'Cerebellum'};

%% Reference lead fields

ref = sensor_values_bem;  % whole-head channels x oriented sources

assert(size(ref, 1) == numel(grad.label), ...
    'Reference BEM channel count does not match grad.label.');
assert(size(ref, 2) == size(sourcemodel.ori, 1), ...
    'Reference BEM source count does not match sourcemodel.');
assert(numel(cortex_mask) == size(ref, 2), ...
    'cortex_mask length does not match BEM source count.');

% Source indices are taken directly from the main script.
xyz_idx = [idx_x(:); idx_y(:); idx_z(:); ...
           idx_x_c(:); idx_y_c(:); idx_z_c(:)];
assert(all(xyz_idx >= 1 & xyz_idx <= size(ref, 2)), ...
    'One or more XYZ source indices are out of range.');

ref_cortex = ref(:, cortex_mask);
ref_sub = cat(3, ref(:, idx_x),   ref(:, idx_y),   ref(:, idx_z));
ref_cb  = cat(3, ref(:, idx_x_c), ref(:, idx_y_c), ref(:, idx_z_c));
clear xyz_idx

%% Recalculate each BEM and compare with the reference

skull_results = struct([]);
skull_summary = table();

for k = 1:numel(skull_values)
    skull = skull_values(k);
    fprintf('\nBEM skull conductivity: %.3f vs %.3f S/m\n', skull, ref_value);

    % HBF BEM: brain / skull / scalp, inner to outer (geometry unchanged).
    ci = [0.33, skull, 0.43];
    cfg = [];
    cfg.method = 'hbf';
    cfg.checkmesh = 1;
    cfg.conductivity = [ci; ci(2:3), 0];
    hm = ft_prepare_headmodel(cfg, bnd);

    % Recalculate the whole-head lead fields without rank reduction.
    cfg = [];
    cfg.sourcemodel = all_sources;
    cfg.headmodel = hm;
    cfg.grad = grad;
    cfg.reducerank = 'no';
    fwd_skull = ft_prepare_leadfield(cfg);

    assert(numel(fwd_skull.leadfield) == size(ref, 2), ...
        'Recomputed leadfield/source count mismatch.');
    test = zeros(size(ref));
    for i = 1:size(test, 2)
        assert(~isempty(fwd_skull.leadfield{i}), ...
            'Empty BEM leadfield at source %d.', i);
        test(:, i) = fwd_skull.leadfield{i} * sourcemodel.ori(i, :)';
    end

    % Cortex: individual fixed-orientation dipoles.
    [rdm_c, mag_c] = compute_rdm_mag_single_sensor_axis( ...
        ref_cortex, test(:, cortex_mask));

    % Subcortex and cerebellum: stacked X/Y/Z, one value per location.
    test_sub = cat(3, test(:, idx_x),   test(:, idx_y),   test(:, idx_z));
    test_cb  = cat(3, test(:, idx_x_c), test(:, idx_y_c), test(:, idx_z_c));
    [rdm_s, mag_s] = compute_stacked_rdm_mag(ref_sub, test_sub, 'xyz');
    [rdm_b, mag_b] = compute_stacked_rdm_mag(ref_cb,  test_cb,  'xyz');

    % Store individual metrics; MAG retains its sign.
    skull_results(k).reference_conductivity = ref_value;
    skull_results(k).conductivity = skull;
    skull_results(k).cortex.RDM = rdm_c(:);
    skull_results(k).cortex.MAG = mag_c(:);
    skull_results(k).subcortex.RDM = rdm_s(:);
    skull_results(k).subcortex.MAG = mag_s(:);
    skull_results(k).cerebellum.RDM = rdm_b(:);
    skull_results(k).cerebellum.MAG = mag_b(:);

    % Summarise the typical and upper-tail errors only.
    rdms = {rdm_c(:), rdm_s(:), rdm_b(:)};
    mags = {mag_c(:), mag_s(:), mag_b(:)};
    for r = 1:numel(regions)
        R = rdms{r};
        M = mags{r};
        R = R(isfinite(R));
        M = abs(M(isfinite(M)));
        assert(~isempty(R) && ~isempty(M), ...
            'No finite RDM/MAG values for %s at %.3f S/m.', regions{r}, skull);

        row = table(skull, string(regions{r}), ...
            median(R), prctile(R, 90), ...
            median(M), prctile(M, 90), ...
            'VariableNames', {'Skull_Spm', 'Region', ...
            'Median_RDM', 'P90_RDM', 'Median_absMAG_pct', 'P90_absMAG_pct'});
        skull_summary = [skull_summary; row];
    end

    clear test test_sub test_cb fwd_skull hm
end

%% Display summary

fprintf('\nBEM skull-conductivity sensitivity (reference %.3f S/m):\n', ref_value);
disp(skull_summary)
