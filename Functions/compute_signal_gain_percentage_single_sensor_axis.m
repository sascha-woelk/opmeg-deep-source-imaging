function signal_gain = compute_signal_gain_percentage_single_sensor_axis(lf_ref, lf_test)
% COMPUTE_SIGNAL_GAIN_PERCENTAGE
%
% Computes source-wise percentage signal gain between two forward models,
% separately for each sensor axis. Sensor selection is performed
% independently for reference and test sensor layouts.
%
% Inputs:
%   lf_ref      : sensors_ref x locations x orientations reference LF
%   lf_test     : sensors_test x locations x orientations test LF
%
% Outputs:
%   signal_gain : [locations x orientations]
%
% Formula:
%   gain = ((test_norm - ref_norm) ./ ref_norm) * 100

% Norm across sensors only
ref_norm  = vecnorm(lf_ref, 2, 1);
test_norm = vecnorm(lf_test, 2, 1);

% Percentage signal gain
gain = ((test_norm - ref_norm) ./ ref_norm) * 100;

% locations x orientations
signal_gain = squeeze(gain);

% % Print summary
% fprintf('  Gain: mean=%.2f%%  min=%.2f%%  max=%.2f%%  NaN=%d\n\n', ...
%     mean(signal_gain(:),'omitnan'), ...
%     min(signal_gain(:)), ...
%     max(signal_gain(:)), ...
%     sum(isnan(signal_gain(:))));