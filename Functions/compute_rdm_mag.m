function [RDM, MAG] = compute_rdm_mag(ref_sensor_values, test_sensor_values, grad, axesNames)

if nargin < 4 || isempty(axesNames)
    axesNames = {'R','T1','T2'};
end

RDM = cell(numel(axesNames), 1);
MAG = cell(numel(axesNames), 1);

for ia = 1:numel(axesNames)
    ax = axesNames{ia};

    idx = endsWith(grad.label, ax);

    d_ref  = ref_sensor_values(idx,:)';
    d_test = test_sensor_values(idx,:)';

    % norms (per source)
    ref_norm  = vecnorm(d_ref, 2, 2);
    test_norm = vecnorm(d_test, 2, 2);

    % avoid division by zero
    ref_norm(ref_norm == 0) = eps;
    test_norm(test_norm == 0) = eps;

    % normalize (shape only)
    d_ref_n  = d_ref  ./ ref_norm;
    d_test_n = d_test ./ test_norm;

    % RDM (unitless shape mismatch)
    RDM{ia} = vecnorm(d_test_n - d_ref_n, 2, 2);

    % MAG% (amplitude mismatch)
    MAG{ia} = 100 * (test_norm ./ ref_norm - 1);
end
end