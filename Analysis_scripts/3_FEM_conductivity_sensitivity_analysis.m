%% FEM test-conductivity sensitivity -- whole-head triaxial array
% Run AFTER MAIN_compare_forward_models_NEW.m (do not clear workspace).
%
% Precomputed DUNEuro solutions in femDir (e.g. for the eyes):
%   fem_outputs_eyes_1_79.mat  -- reference (1.79 S/m)
%   fem_outputs_eyes_1_5.mat   -- test      (1.50 S/m)
%   fem_outputs_eyes_0_5.mat   -- test      (0.50 S/m)
%
% Assumes the filenames refer to test-compartment conductivity in S/m.
% Uses the same methods as the BEM conductivity sensitivity analysis:
%   Cortex: fixed-orientation dipoles, single-axis RDM/MAG.
%   Subcortex/cerebellum: stacked XYZ dipoles, one result per location.
%   Sensors: all channels in the whole-head triaxial array.
%
% Outputs:
%   fem_test_results -- per-source/location RDM and signed MAG (%)
%   fem_test_summary -- median and 99th percentile of RDM and |MAG%|
%
% Requires femDir, grad, sourcemodel, cortex_mask, idx_x/y/z,
% idx_x_c/y_c/z_c, compute_rdm_mag_single_sensor_axis and
% compute_stacked_rdm_mag from the main script.

%% Configuration: eyes

ref_value = 1.79;
ref_file = 'fem_outputs_eyes_1_79.mat';
test_values = [1.5, 0.5];
test_files = {'fem_outputs_eyes_1_5.mat', 'fem_outputs_eyes_0_5.mat'};
regions = {'Cortex', 'Subcortex', 'Cerebellum'};

%% Configuration: skull

ref_value = 0.008;
ref_file = 'fem_outputs_venant_whole_brain.mat';
test_values = [0.004, 0.02];
test_files = {'fem_outputs_skull_0_004.mat', 'fem_outputs_skull_0_02.mat'};
regions = {'Cortex', 'Subcortex', 'Cerebellum'};

%% Load reference FEM

ref_path = fullfile(femDir, ref_file);
assert(isfile(ref_path), 'Reference FEM file not found: %s', ref_path);
S = load(ref_path, 'fem_leadfields');
assert(isfield(S, 'fem_leadfields') && isfield(S.fem_leadfields, 'leadfield'), ...
    'Expected fem_leadfields.leadfield in %s', ref_path);

ref_struct = S.fem_leadfields;
ref = cell2mat(ref_struct.leadfield');  % channels x oriented sources

% Optional metadata for verifying the same source/channel ordering.
ref_pos = [];
ref_labels = [];
if isfield(ref_struct, 'pos'),   ref_pos = ref_struct.pos;     end
if isfield(ref_struct, 'label'), ref_labels = ref_struct.label; end
clear S ref_struct

assert(size(ref, 1) == numel(grad.label), ...
    'Reference FEM channel count does not match grad.label.');
assert(size(ref, 2) == size(sourcemodel.ori, 1), ...
    'Reference FEM source count does not match sourcemodel.');
assert(numel(cortex_mask) == size(ref, 2), ...
    'cortex_mask length does not match FEM source count.');

% Source indices are taken directly from the main script.
sub_idx = {idx_x, idx_y, idx_z};
cb_idx  = {idx_x_c, idx_y_c, idx_z_c};
xyz_idx = [idx_x(:); idx_y(:); idx_z(:); ...
           idx_x_c(:); idx_y_c(:); idx_z_c(:)];
assert(all(xyz_idx >= 1 & xyz_idx <= size(ref, 2)), ...
    'One or more XYZ source indices are out of range.');

ref_cortex = ref(:, cortex_mask);
ref_sub = cat(3, ref(:, idx_x),   ref(:, idx_y),   ref(:, idx_z));
ref_cb  = cat(3, ref(:, idx_x_c), ref(:, idx_y_c), ref(:, idx_z_c));
clear ref xyz_idx

%% Compare each FEM against the reference

fem_test_results = struct([]);
fem_test_summary = table();

for k = 1:numel(test_values)
    test_cond = test_values(k);
    test_path = fullfile(femDir, test_files{k});
    assert(isfile(test_path), 'Test FEM file not found: %s', test_path);
    fprintf('\nFEM test conductivity: %.3f vs %.3f S/m\n', test_cond, ref_value);

    S = load(test_path, 'fem_leadfields');
    assert(isfield(S, 'fem_leadfields') && isfield(S.fem_leadfields, 'leadfield'), ...
        'Expected fem_leadfields.leadfield in %s', test_path);
    test_struct = S.fem_leadfields;
    clear S

    % Compare source positions and channel labels where available.
    if ~isempty(ref_pos) && isfield(test_struct, 'pos')
        test_pos = test_struct.pos;
        assert(isequal(size(ref_pos), size(test_pos)) && ...
               all(abs(double(ref_pos(:)) - double(test_pos(:))) < 1e-10), ...
            'FEM source positions/order differ in %s', test_files{k});
    end
    if ~isempty(ref_labels) && isfield(test_struct, 'label')
        assert(isequal(string(ref_labels(:)), string(test_struct.label(:))), ...
            'FEM channel labels/order differ in %s', test_files{k});
    end

    test = cell2mat(test_struct.leadfield');
    clear test_struct test_pos
    assert(isequal(size(test), ...
        [size(ref_cortex, 1), size(sourcemodel.ori, 1)]), ...
        'FEM leadfield dimensions differ in %s', test_files{k});

    % Cortex: individual fixed-orientation dipoles.
    [rdm_c, mag_c] = compute_rdm_mag_single_sensor_axis( ...
        ref_cortex, test(:, cortex_mask));

    % Subcortex and cerebellum: stacked X/Y/Z, one value per location.
    test_sub = cat(3, test(:, sub_idx{1}), test(:, sub_idx{2}), test(:, sub_idx{3}));
    test_cb  = cat(3, test(:, cb_idx{1}),  test(:, cb_idx{2}),  test(:, cb_idx{3}));
    [rdm_s, mag_s] = compute_stacked_rdm_mag(ref_sub, test_sub, 'xyz');
    [rdm_b, mag_b] = compute_stacked_rdm_mag(ref_cb,  test_cb,  'xyz');

    % Save individual metrics (MAG retains its sign).
    fem_test_results(k).reference_conductivity = ref_value;
    fem_test_results(k).conductivity = test_cond;
    fem_test_results(k).filename = test_files{k};
    fem_test_results(k).cortex.RDM = rdm_c(:);
    fem_test_results(k).cortex.MAG = mag_c(:);
    fem_test_results(k).subcortex.RDM = rdm_s(:);
    fem_test_results(k).subcortex.MAG = mag_s(:);
    fem_test_results(k).cerebellum.RDM = rdm_b(:);
    fem_test_results(k).cerebellum.MAG = mag_b(:);

    % Summarise the typical and upper-tail errors only.
    rdms = {rdm_c(:), rdm_s(:), rdm_b(:)};
    mags = {mag_c(:), mag_s(:), mag_b(:)};
    for r = 1:numel(regions)
        R = rdms{r};
        M = mags{r};
        R = R(isfinite(R));
        M = abs(M(isfinite(M)));
        assert(~isempty(R) && ~isempty(M), ...
            'No finite RDM/MAG values for %s at %.3f S/m.', regions{r}, test_cond);

        row = table(test_cond, string(regions{r}), ...
            median(R), prctile(R, 90), ...
            median(M), prctile(M, 90), ...
            'VariableNames', {'test_Spm', 'Region', ...
            'Median_RDM', 'P90_RDM', 'Median_absMAG_pct', 'P90_absMAG_pct'});
        fem_test_summary = [fem_test_summary; row];
    end

    clear test test_sub test_cb
end

%% Display summary

fprintf('\nFEM test-conductivity sensitivity (reference %.3f S/m):\n', ref_value);
disp(fem_test_summary)
