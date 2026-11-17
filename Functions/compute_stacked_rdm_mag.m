function [RDM, MAG] = compute_stacked_rdm_mag(lf_ref, lf_test, source_orientation)
% COMPUTE_STACKED_RDM_MAG
%
% Computes source-wise relative difference measures and magnitude error
% between two forward models across all dipole orientations, separately
% for each sensor axis.
%
% Inputs:
%   lf_ref      : sensors x locations x 3 orientations reference LF
%   lf_test     : sensors x locations x 3 orientations test LF
%   source_orientation : expected orientation tag, must be exactly 'xyz'
%
% Outputs:
%   RDM  : [nLocations x 1] relative difference measures
%   MAG  : [nLocations x 1] magnitude error

% Confirm correct input settings
if ~strcmp(source_orientation, 'xyz')
    error('source_orientation must be exactly ''xyz''. Got: ''%s''.', source_orientation);
end

% Number of source locations
nLoc = size(lf_ref,2);

for i = 1:nLoc

    % Extract sensors x orientations
    A = lf_ref(:,i,:);
    B = lf_test(:,i,:);

    % Stack all datapoints
    A = A(:);
    B = B(:);

    d_ref  = A';
    d_test = B';

    % norms (per source)
    ref_norm  = norm(d_ref, 2);
    test_norm = norm(d_test, 2);

    % avoid division by zero
    ref_norm(ref_norm == 0) = eps;
    test_norm(test_norm == 0) = eps;

    % normalize (shape only)
    d_ref_n  = d_ref  ./ ref_norm;
    d_test_n = d_test ./ test_norm;

    % RDM (unitless shape mismatch)
    RDM(i) = norm(d_test_n - d_ref_n, 2);

    % MAG% (amplitude mismatch)
    MAG(i) = 100 * (test_norm ./ ref_norm - 1);

end