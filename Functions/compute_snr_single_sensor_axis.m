function snr_dB = compute_snr_single_sensor_axis(sensorValues, dipoleStrength)
% COMPUTE_SNR  Compute per-source SNR following Goldenholz et al. (2009)
%
% Inputs:
%   sensorValues   - [nChan x nSources] forward model topographies
%   dipoleStrength - source amplitude in A*m        (default: 10e-9)
%
% Output:
%   snr_dB         - [1 x nSources] SNR in dB per source

if nargin < 2 || isempty(dipoleStrength), dipoleStrength = 10e-9; end

% 0) select only the two sensors with the maximum and minimum amplitude per
% source
min_value = min(sensorValues,[],1);
max_value = max(sensorValues,[],1);
sensorValues = [min_value;max_value];

% 1) select sensor values
b = sensorValues;
N = size(b, 1);

% 2) noise variance
s2 = 1e4 * (1e-15)^2 * ones(N, 1);

% 3) SNR
% snr_lin = (dipoleStrength^2 / N) * sum(b.^2 ./ s2, 1); % mean
snr_lin = dipoleStrength^2 * median(b.^2 ./ s2, 1); % median

% 4) Convert to dB
snr_dB  = 10 * log10(snr_lin);

fprintf('SNR range: %.1f to %.1f dB  (median %.1f dB)\n', ...
    min(snr_dB), max(snr_dB), median(snr_dB));