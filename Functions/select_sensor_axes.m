function axis_values = select_sensor_axes(sensor_values, grad, axesNames)
% SELECT_SENSOR_AXES
%
% Selects sensor channels belonging to specified sensor axes.
%
% Inputs:
%   sensor_values : [nChan x nSources] forward model values
%   grad          : FieldTrip grad structure containing .label
%   axesNames     : cell array of axis suffixes, e.g. {'R','T1','T2'}
%
% Output:
%   axis_values   : cell array, each element [nAxisChan x nSources]

    if nargin < 3 || isempty(axesNames)
        axesNames = {'R','T1','T2'};
    end

    axis_values = cell(numel(axesNames),1);

    for ia = 1:numel(axesNames)

        ax = axesNames{ia};

        idx = endsWith(grad.label, ax);

        if ~any(idx)
            warning('No channels found for axis %s', ax);
        end

        axis_values{ia} = sensor_values(idx,:);

    end

end