function grad_out = thin_grad_even(grad_in, K, seedMode)
%THIN_GRAD_EVEN Thin a FieldTrip-like grad struct to K channels
% while preserving approximately even spatial coverage using
% farthest-point sampling on chanpos.
%
% Usage:
%   grad_out = thin_grad_even(grad_in, K)
%   grad_out = thin_grad_even(grad_in, K, 'centroid')
%   grad_out = thin_grad_even(grad_in, K, seedIdx)
%
% Inputs:
%   grad_in   - grad struct with channel-aligned fields
%   K         - number of channels to keep
%   seedMode  - 'centroid' (default) or numeric seed index
%
% Output:
%   grad_out  - thinned grad struct

    if nargin < 3 || isempty(seedMode)
        seedMode = 'centroid';
    end

    P = grad_in.chanpos;
    N = size(P, 1);

    if K > N
        error('K must be <= number of channels in grad_in');
    elseif K == N
        grad_out = grad_in;
        return;
    end

    % choose seed
    if ischar(seedMode) || isstring(seedMode)
        switch lower(string(seedMode))
            case "centroid"
                c = mean(P, 1);
                [~, seedIdx] = min(sum((P - c).^2, 2));
            otherwise
                error('Unknown seedMode');
        end
    else
        seedIdx = seedMode;
        if seedIdx < 1 || seedIdx > N
            error('seedIdx out of range');
        end
    end

    % farthest-point sampling
    keep = false(N,1);
    keep(seedIdx) = true;

    dmin = sum((P - P(seedIdx,:)).^2, 2);

    for k = 2:K
        dmin(keep) = -inf;
        [~, idx] = max(dmin);
        keep(idx) = true;

        d = sum((P - P(idx,:)).^2, 2);
        dmin = min(dmin, d);
    end

    idx = find(keep);
    grad_out = grad_in;

    % subset channel-aligned fields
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

    % subset coil-aligned fields, if channel-aligned in this grad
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

    % subset tra consistently
    if isfield(grad_in, 'tra')
        if all(size(grad_in.tra) == [N N])
            grad_out.tra = grad_in.tra(idx, idx);
        elseif size(grad_in.tra, 2) == N
            grad_out.tra = grad_in.tra(:, idx);
        end
    end
end