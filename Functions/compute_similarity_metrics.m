function [CC, RE] = compute_similarity_metrics(ref_sensor_values, test_sensor_values, grad, axesNames)
% COMPUTE_SIMILARITY_METRICS  CC and RE between two forward model topographies
%
% Inputs:
%   d_ref      - [nChan x nSources] reference forward model
%   d_test     - [nChan x nSources] test forward model
%   grad       - FieldTrip grad struct with .label
%   axesNames  - cell of sensor axis suffixes (default: {'R','T1','T2'})
%
% Outputs:
%   CC         - {nAxes x 1} cell, each [nSources x 1] correlation coefficient
%   RE         - {nAxes x 1} cell, each [nSources x 1] relative error

% ---- defaults ----
if nargin < 4 || isempty(axesNames)
    axesNames = {'R','T1','T2'};
end

% ---- preassign ----
CC = cell(numel(axesNames), 1);
RE = cell(numel(axesNames), 1); 

% ---- calculate metrics ----
for ia = 1:numel(axesNames)
    ax = axesNames(ia);

    % pick subset of predicted values for the current axis
    idx = endsWith(grad.label,ax);
    d_ref  = ref_sensor_values(idx,:)'; % sources x sensors
    d_test = test_sensor_values(idx,:)';
    
    % Means across sensors (per source)
    d_ref_mean  = mean(d_ref, 2);
    d_test_mean = mean(d_test, 2);
    
    % Centered
    d_ref_c  = d_ref  - d_ref_mean;
    d_test_c = d_test - d_test_mean;
    
    % CC: corr per source row (dot product / norms)
    CC{ia} = diag(d_ref_c * d_test_c') ./ (vecnorm(d_ref_c,2,2) .* vecnorm(d_test_c,2,2));

    % RE: ||d_ref - d_test|| / ||d_ref|| per source
    RE{ia} = vecnorm(d_ref - d_test, 2, 2) ./ vecnorm(d_ref, 2, 2);
    
    % Print per axis
    fprintf('Axis %s:\n', ax{:});
    fprintf('  CC: mean=%.3f  min=%.3f  max=%.3f  NaN=%d\n', ...
        mean(CC{ia},'omitnan'), min(CC{ia}), max(CC{ia}), sum(isnan(CC{ia})));
    fprintf('  RE: mean=%.3f  min=%.3f  max=%.3f\n\n', ...
        mean(RE{ia},'omitnan'), min(RE{ia}), max(RE{ia}));

end