function CC = compute_stacked_orientation_correlation(lf_ref, lf_test, grad, axesNames)
% COMPUTE_STACKED_ORIENTATION_CORRELATION
%
% Computes source-wise correlation between two forward models across all
% dipole orientations, separately for each sensor axis.
%
% Inputs:
%   lf_ref      : sensors x locations x 3 orientations reference LF
%   lf_test     : sensors x locations x 3 orientations test LF
%   grad        : FieldTrip grad struct with .label
%   axesNames   : cell of sensor axis suffixes (default: {'R','T1','T2'})
%
% Outputs:
%   CC          : {nAxes x 1} cell, each [nLocations x 1] correlation

    % ---- defaults ----
    if nargin < 4 || isempty(axesNames)
        axesNames = {'R','T1','T2'};
    end

    nAxes = numel(axesNames);

    % ---- preallocate ----
    CC = cell(nAxes,1);

    % ---- compute per axis ----
    for ia = 1:nAxes

        ax = axesNames{ia};

        % Select sensors for this axis only
        sensorIdx = endsWith(grad.label, ax);

        % Restrict leadfields
        lf_ref_ax  = lf_ref(sensorIdx,:,:);
        lf_test_ax = lf_test(sensorIdx,:,:);

        % Number of source locations
        nLoc = size(lf_ref_ax,2);

        cc_axis = zeros(nLoc,1);

        for i = 1:nLoc

            % Extract sensors x orientations
            A = lf_test_ax(:,i,:);
            B = lf_ref_ax(:,i,:);

            % Stack all orientations for this axis
            vA = A(:);
            vB = B(:);

            % Correlation across stacked orientations
            cc_axis(i) = corr(vA,vB);

        end

        CC{ia} = cc_axis;

        % ---- Print per axis ----
        fprintf('Axis %s:\n', ax);
        fprintf('  CC: mean=%.3f  min=%.3f  max=%.3f  NaN=%d\n\n', ...
            mean(CC{ia},'omitnan'), ...
            min(CC{ia}), ...
            max(CC{ia}), ...
            sum(isnan(CC{ia})));

    end

end