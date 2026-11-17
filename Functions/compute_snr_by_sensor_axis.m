function snr_dB = compute_snr_by_sensor_axis(sensorValues, grad, dipoleStrength, axesNames)
% COMPUTE_SNR_BY_SENSOR_AXIS
%
% Computes source-wise SNR following Goldenholz et al. (2009),
% separately for each sensor axis.
%
% Inputs:
%   sensorValues   : [nSensors x nSources] forward model topographies
%   grad           : FieldTrip grad struct with .label
%   dipoleStrength : source amplitude in A*m (default: 10e-9)
%   axesNames      : cell of sensor axis suffixes (default: {'R','T1','T2'})
%
% Outputs:
%   snr_dB         : {nAxes x 1} cell, each [1 x nSources] SNR in dB
%
% Formula:
%   SNR = 10*log10(dipoleStrength^2 * median(b.^2 ./ sigma^2))
%
% Reference:
%   Goldenholz et al. (2009)

    % ---- defaults ----
    if nargin < 4 || isempty(axesNames)
        axesNames = {'R','T1','T2'};
    end

    if nargin < 3 || isempty(dipoleStrength)
        dipoleStrength = 10e-9;
    end

    nAxes = numel(axesNames);

    snr_dB = cell(nAxes,1);

    for ia = 1:nAxes

        ax = axesNames{ia};

        % Select sensors belonging to this axis
        idx = endsWith(grad.label, ax);

        % Restrict forward model
        b = sensorValues(idx,:);

        N = size(b,1);

        % Noise variance (same as original implementation)
        s2 = 1e4 * (1e-15)^2 * ones(N,1);

        % Compute SNR
        snr_lin = dipoleStrength^2 * median(b.^2 ./ s2, 1);

        snr_axis = 10 * log10(snr_lin);

        snr_dB{ia} = snr_axis;

        % Summary
        fprintf('Axis %s:\n', ax);
        fprintf('  Sensors: %d\n', sum(idx));
        fprintf('  SNR: mean=%.2f dB  min=%.2f dB  max=%.2f dB\n\n', ...
            mean(snr_axis,'omitnan'), ...
            min(snr_axis), ...
            max(snr_axis));

    end

end