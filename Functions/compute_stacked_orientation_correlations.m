function CC = compute_stacked_orientation_correlations(lf_ref, lf_test, source_orientation)
% COMPUTE_STACKED_ORIENTATION_CORRELATION
%
% Computes source-wise correlation between two forward models across all
% dipole orientations, separately for each sensor axis.
%
% Inputs:
%   lf_ref      : sensors x locations x 3 orientations reference LF
%   lf_test     : sensors x locations x 3 orientations test LF
%   source_orientation : expected orientation tag, must be exactly 'xyz'
%
% Outputs:
%   CC          : array [nLocations x 1] correlation

% Confirm correct input settings
if ~strcmp(source_orientation, 'xyz')
    error('source_orientation must be exactly ''xyz''. Got: ''%s''.', source_orientation);
end

% Number of source locations
nLoc = size(lf_ref,2);

for i = 1:nLoc

    % Extract sensors x orientations
    A = lf_test(:,i,:);
    B = lf_ref(:,i,:);

    % Stack all datapoints
    A = A(:);
    B = B(:);

    % Correlation across stacked orientations
    CC(i) = corr(A,B);

end

fprintf('  CC: mean=%.3f  min=%.3f  max=%.3f  NaN=%d\n\n', ...
    mean(CC,'omitnan'), ...
    min(CC), ...
    max(CC), ...
    sum(isnan(CC)));

end