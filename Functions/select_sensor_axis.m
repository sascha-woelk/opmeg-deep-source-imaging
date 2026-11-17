function axis_values = select_sensor_axis(sensor_values, grad, axis_name)
% SELECT_SENSOR_AXIS
%
% Selects sensor channels belonging to a specified sensor axis.
%
% Inputs:
%   sensor_values : [nChan x nSources] forward model values
%   grad          : FieldTrip grad structure containing .label
%   axis_name     : string 'R','T1','T2'
%
% Output:
%   axis_values   : cell array, each element [nAxisChan x nSources]

     if nargin < 3 || isempty(axis_name)
        axis_name = 'R';
    end

    idx = endsWith(grad.label, axis_name);

    if ~any(idx)
        warning('No channels found for axis %s', axis_name);
    end

    % Use MATLAB's direct indexing – no loop, no manual preallocation needed
    if ndims(sensor_values) == 3
        axis_values = sensor_values(idx, :, :);
    else
        axis_values = sensor_values(idx, :);
    end
end

