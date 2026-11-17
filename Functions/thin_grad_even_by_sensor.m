function [grad_out, chan_mask, sensor_mask, kept_sensor_ids] = thin_grad_even_by_sensor(grad_in, Ksensor, seedMode)
%THIN_GRAD_EVEN_BY_SENSOR Thin a grad struct by physical sensor site.
% Keeps all axes (R/T1/T2) for each selected sensor.
%
% Outputs:
%   grad_out         - subsetted grad struct
%   chan_mask        - logical mask over original channels
%   sensor_mask      - logical mask over unique sensor sites
%   kept_sensor_ids  - cell array of retained sensor base names

    if nargin < 3 || isempty(seedMode)
        seedMode = 'centroid';
    end

    labels = grad_in.label;
    Nchan = numel(labels);

    sensor_id = cell(Nchan,1);
    axis_id   = cell(Nchan,1);

    for i = 1:Nchan
        tok = regexp(strtrim(labels{i}), '^(.*)-(R|T1|T2)$', 'tokens', 'once');
        if isempty(tok)
            error('Label "%s" does not match expected pattern <sensor>-<axis>', labels{i});
        end
        sensor_id{i} = tok{1};
        axis_id{i}   = tok{2};
    end

    [uniqueSensors, ~, sensorGroup] = unique(sensor_id, 'stable');
    Nsensor = numel(uniqueSensors);

    if Ksensor > Nsensor
        error('Ksensor must be <= number of physical sensors');
    elseif Ksensor == Nsensor
        chan_mask = true(Nchan,1);
        sensor_mask = true(Nsensor,1);
        kept_sensor_ids = uniqueSensors;
        grad_out = subset_grad_internal(grad_in, chan_mask);
        return;
    end

    % representative position per physical sensor
    P = zeros(Nsensor, 3);
    for s = 1:Nsensor
        idxs = find(sensorGroup == s);
        P(s,:) = mean(grad_in.chanpos(idxs,:), 1);
    end

    % choose seed
    if ischar(seedMode) || isstring(seedMode)
        switch lower(string(seedMode))
            case "centroid"
                c = mean(P,1);
                [~, seedIdx] = min(sum((P - c).^2, 2));
            otherwise
                error('Unknown seedMode');
        end
    else
        seedIdx = seedMode;
        if seedIdx < 1 || seedIdx > Nsensor
            error('seed sensor index out of range');
        end
    end

    % farthest-point sampling on sensor sites
    sensor_mask = false(Nsensor,1);
    sensor_mask(seedIdx) = true;

    dmin = sum((P - P(seedIdx,:)).^2, 2);

    for k = 2:Ksensor
        dmin(sensor_mask) = -inf;
        [~, idx] = max(dmin);
        sensor_mask(idx) = true;

        d = sum((P - P(idx,:)).^2, 2);
        dmin = min(dmin, d);
    end

    % expand sensor selection to channels
    chan_mask = sensor_mask(sensorGroup);
    kept_sensor_ids = uniqueSensors(sensor_mask);

    % subset grad
    grad_out = subset_grad_internal(grad_in, chan_mask);

    % sanity check: full triplets retained
    for s = find(sensor_mask(:))'
        idxs = find(sensorGroup == s);
        ax = axis_id(idxs);
        if ~all(ismember({'R','T1','T2'}, ax))
            warning('Selected sensor %s does not contain a full R/T1/T2 triplet.', uniqueSensors{s});
        end
    end
end

function grad_out = subset_grad_internal(grad_in, keep)
    idx = find(keep);
    N = numel(keep);

    grad_out = grad_in;

    channel_fields = {'label','chanpos','chanori','chantype','chanunit'};
    for f = 1:numel(channel_fields)
        name = channel_fields{f};
        if isfield(grad_in, name)
            val = grad_in.(name);
            if iscell(val)
                if size(val,1) == N
                    grad_out.(name) = val(idx,:);
                elseif size(val,2) == N
                    grad_out.(name) = val(:,idx);
                end
            else
                if size(val,1) == N
                    grad_out.(name) = val(idx,:);
                elseif size(val,2) == N
                    grad_out.(name) = val(:,idx);
                end
            end
        end
    end

    coil_fields = {'coilpos','coilori'};
    for f = 1:numel(coil_fields)
        name = coil_fields{f};
        if isfield(grad_in, name)
            val = grad_in.(name);
            if size(val,1) == N
                grad_out.(name) = val(idx,:);
            elseif size(val,2) == N
                grad_out.(name) = val(:,idx);
            end
        end
    end

    if isfield(grad_in, 'tra')
        if all(size(grad_in.tra) == [N N])
            grad_out.tra = grad_in.tra(idx, idx);
        elseif size(grad_in.tra, 2) == N
            grad_out.tra = grad_in.tra(:, idx);
        end
    end
end