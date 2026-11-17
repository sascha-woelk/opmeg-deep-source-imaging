function signal_gain = compute_signal_gain_percentage(lf_ref, lf_test, grad_ref, grad_test, axesNames)
% COMPUTE_SIGNAL_GAIN_PERCENTAGE
%
% Computes source-wise percentage signal gain between two forward models,
% separately for each sensor axis. Sensor selection is performed
% independently for reference and test sensor layouts.
%
% Inputs:
%   lf_ref      : sensors_ref x locations x orientations reference LF
%   lf_test     : sensors_test x locations x orientations test LF
%   grad_ref    : FieldTrip grad struct for reference sensors
%   grad_test   : FieldTrip grad struct for test sensors
%   axesNames   : cell of sensor axis suffixes (default: {'R','T1','T2'})
%
% Outputs:
%   signal_gain : {nAxes x 1} cell, each [locations x orientations]
%
% Formula:
%   gain = ((test_norm - ref_norm) ./ ref_norm) * 100

    % ---- defaults ----
    if nargin < 5 || isempty(axesNames)
        axesNames = {'R','T1','T2'};
    end

    nAxes = numel(axesNames);

    signal_gain = cell(nAxes,1);

    for ia = 1:nAxes

        ax = axesNames{ia};

        % Select matching axis sensors independently
        idx_ref  = endsWith(grad_ref.label, ax);
        idx_test = endsWith(grad_test.label, ax);

        % Restrict leadfields
        lf_ref_ax  = lf_ref(idx_ref,:,:);
        lf_test_ax = lf_test(idx_test,:,:);

        % Norm across sensors only
        ref_norm  = vecnorm(lf_ref_ax, 2, 1);
        test_norm = vecnorm(lf_test_ax, 2, 1);

        % Percentage signal gain
        gain = ((test_norm - ref_norm) ./ ref_norm) * 100;

        % locations x orientations
        signal_gain{ia} = squeeze(gain);

        % Print summary
        fprintf('Axis %s:\n', ax);
        fprintf('  Ref sensors: %d | Test sensors: %d\n', ...
            sum(idx_ref), sum(idx_test));
        fprintf('  Gain: mean=%.2f%%  min=%.2f%%  max=%.2f%%  NaN=%d\n\n', ...
            mean(signal_gain{ia}(:),'omitnan'), ...
            min(signal_gain{ia}(:)), ...
            max(signal_gain{ia}(:)), ...
            sum(isnan(signal_gain{ia}(:))));

    end

end