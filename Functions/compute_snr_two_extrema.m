function snr_dB = compute_snr_two_extrema(sensorValues, dipoleStrength)

% COMPUTE_SNR_TWO_EXTREMA
% Compute per-source SNR using the positive and negative extrema
% of each source's lead-field topography.
%
% Inputs:
%   sensorValues   - [nChan x nSources] lead-field values
%   dipoleStrength - source amplitude in A*m (default: 10e-9)
%
% Output:
%   snr_dB         - [1 x nSources] SNR in dB per source

if nargin < 2 || isempty(dipoleStrength)
    dipoleStrength = 10e-9;  % 10 nAm
end

% Noise variance
noiseVariance = 1e4 * (1e-15)^2;  % 1e4 fT^2

% Identify the negative and positive field extrema for each source
negativeExtrema = min(sensorValues, [], 1);
positiveExtrema = max(sensorValues, [], 1);

% Use the magnitude of each extremum.
% Squaring removes the sign, so both dipolar extrema contribute
% positively to the signal power.
extremeFieldPower = mean([
    abs(negativeExtrema).^2
    abs(positiveExtrema).^2
], 1);

% Source SNR
snr_linear = (dipoleStrength^2 / noiseVariance) .* extremeFieldPower;

% Convert to decibels
snr_dB = 10 * log10(snr_linear);

fprintf('SNR range: %.1f to %.1f dB (median %.1f dB)\n', ...
    min(snr_dB), max(snr_dB), median(snr_dB));

end