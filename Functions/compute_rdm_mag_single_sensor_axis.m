function [RDM, MAG] = compute_rdm_mag_single_sensor_axis(ref_sensor_values, test_sensor_values)

    d_ref  = ref_sensor_values';
    d_test = test_sensor_values';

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
    RDM = vecnorm(d_test_n - d_ref_n, 2, 2);

    % MAG% (amplitude mismatch)
    MAG = 100 * (test_norm ./ ref_norm - 1);

    % MAG (amplitude mismatch)
    % MAG = (test_norm ./ ref_norm);

end