function [CC, RE] = compute_similarity_metrics_single_sensor_axis(ref_sensor_values, test_sensor_values)
% COMPUTE_SIMILARITY_METRICS  CC and RE between two forward model topographies
%
% Inputs:
%   d_ref      - [nChan x nSources] reference forward model
%   d_test     - [nChan x nSources] test forward model
%
% Outputs:
%   CC  : [nLocations x 1] correlation coefficients
%   RE  : [nLocations x 1] relative errors in percent

% ---- calculate metrics ----
% pick subset of predicted values for the current axis
d_ref  = ref_sensor_values'; % sources x sensors
d_test = test_sensor_values';

% Means across sensors (per source)
d_ref_mean  = mean(d_ref, 2);
d_test_mean = mean(d_test, 2);

% Centered
d_ref_c  = d_ref  - d_ref_mean;
d_test_c = d_test - d_test_mean;

% CC: corr per source row (dot product / norms)
% CC = diag(d_ref_c * d_test_c') ./ (vecnorm(d_ref_c,2,2) .* vecnorm(d_test_c,2,2));
dot_prod = sum(d_ref_c .* d_test_c, 2);  % [nSources x 1]
norm_ref = vecnorm(d_ref_c, 2, 2);
norm_test = vecnorm(d_test_c, 2, 2);
CC = dot_prod ./ (norm_ref .* norm_test);
CC(norm_ref == 0 | norm_test == 0) = NaN;

% RE: ||d_ref - d_test|| / ||d_ref|| per source
% RE = vecnorm(d_ref - d_test, 2, 2) ./ vecnorm(d_ref, 2, 2);
norm_ref = vecnorm(d_ref, 2, 2);
RE = vecnorm(d_ref - d_test, 2, 2) ./ norm_ref * 100;
RE(norm_ref == 0) = NaN;

% Print
fprintf('  CC: mean=%.3f  min=%.3f  max=%.3f  NaN=%d\n', ...
    mean(CC,'omitnan'), min(CC), max(CC), sum(isnan(CC)));
fprintf('  RE: mean=%.3f  min=%.3f  max=%.3f\n\n', ...
    mean(RE,'omitnan'), min(RE), max(RE));