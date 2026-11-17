function snr_dB = compute_snr(sensorValues, grad, dipoleStrength, sensorAxes)
% COMPUTE_SNR  Compute per-source SNR following Goldenholz et al. (2009)
%
% Inputs:
%   sensorValues   - [nChan x nSources] forward model topographies
%   grad           - FieldTrip grad struct with .label
%   dipoleStrength - source amplitude in A*m        (default: 10e-9)
%   sensorAxes     - cell array of axis suffixes    (default: {'R','T1','T2'})
%
% Output:
%   snr_dB         - [1 x nSources] SNR in dB per source

if nargin < 4 || isempty(sensorAxes),     sensorAxes     = {'R','T1','T2'}; end
if nargin < 3 || isempty(dipoleStrength), dipoleStrength = 10e-9;           end

% 1) select channels
idx = false(numel(grad.label), 1);
for k = 1:numel(sensorAxes)
    idx = idx | endsWith(grad.label, sensorAxes{k});
end

b = sensorValues(idx, :);
N = size(b, 1);

% 2) noise variance
s2 = 1e4 * (1e-15)^2 * ones(N, 1);

% 3) SNR
% snr_lin = (dipoleStrength^2 / N) * sum(b.^2 ./ s2, 1); % mean
snr_lin = dipoleStrength^2 * median(b.^2 ./ s2, 1); % median
snr_dB  = 10 * log10(snr_lin);

fprintf('SNR range: %.1f to %.1f dB  (median %.1f dB)\n', ...
    min(snr_dB), max(snr_dB), median(snr_dB));