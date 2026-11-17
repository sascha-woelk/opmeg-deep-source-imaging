function [grad_subset, kept_idx, removed_idx] = filter_sensors(grad, condition_sets)
% Removes sensors that match ANY of the given condition sets (OR logic).
% Within each set, ALL conditions must be true (AND logic).
%
% Input:
%   grad            – FieldTrip grad structure (metres)
%   condition_sets  – cell array of condition sets.
%                     Each set is itself a cell of triplets:
%                       { cut_axis, operator, threshold, ... }
%                     A sensor is removed if it satisfies ALL conditions in
%                     at least ONE set.
%
%   cut_axis  : 'x'  left(-) → right(+)
%               'y'  posterior(-) → anterior/front(+)
%               'z'  inferior(-) → superior(+)
%   operator  : '>'  removes sensors ABOVE threshold
%               '<'  removes sensors BELOW threshold
%   threshold : value in metres
%
% Examples:
%   % Single set — remove face sensors (y > 0)
%   conditions = { {'y', '>', 0} };
%
%   % Two OR-sets — remove face OR neck
%   conditions = {
%       {'y', '>', 0},
%       {'z', '<', -0.05}
%   };
%
%   % Two OR-sets with multiple AND conditions each
%   conditions = {
%       {'x', '>', 0,    'y', '<', 0,    'z', '<', 0.1 },
%       {'x', '>', 0.2,  'y', '<', 0.1,  'z', '<', 0.3 }
%   };

axis_map    = struct('x', 1, 'y', 2, 'z', 3);
n_sensors   = size(grad.chanpos, 1);
remove_mask = false(n_sensors, 1);   % start: keep all, then OR each set

set_strs = cell(1, numel(condition_sets));

for s = 1:numel(condition_sets)
    cset = condition_sets{s};

    if mod(numel(cset), 3) ~= 0
        error('Condition set %d must contain groups of three: cut_axis, operator, threshold.', s);
    end

    set_mask    = true(n_sensors, 1);   % AND within this set
    cond_strs   = cell(1, numel(cset)/3);

    for k = 1:numel(cset)/3
        cut_axis  = cset{(k-1)*3 + 1};
        operator  = cset{(k-1)*3 + 2};
        threshold = cset{(k-1)*3 + 3};

        if ~isfield(axis_map, lower(cut_axis))
            error('cut_axis must be ''x'', ''y'', or ''z''.');
        end
        val = grad.chanpos(:, axis_map.(lower(cut_axis)));

        switch operator
            case '>'
                set_mask = set_mask & (val >  threshold);
            case '<'
                set_mask = set_mask & (val <  threshold);
            case '>='
                set_mask = set_mask & (val >= threshold);
            case '<='
                set_mask = set_mask & (val <= threshold);
            otherwise
                error('operator must be ''>'', ''<'', ''>='' or ''<=''.');
        end

        cond_strs{k} = sprintf('%s %s %.4f', upper(cut_axis), operator, threshold);
    end

    remove_mask = remove_mask | set_mask;                     % OR across sets
    set_strs{s} = ['(' strjoin(cond_strs, ' AND ') ')'];
end

removed_idx = find( remove_mask);
kept_idx    = find(~remove_mask);

grad_subset          = grad;
grad_subset.label    = grad.label(kept_idx);
grad_subset.chanpos  = grad.chanpos(kept_idx, :);
grad_subset.chanori  = grad.chanori(kept_idx, :);
grad_subset.chanunit = grad.chanunit(kept_idx);
grad_subset.chantype = grad.chantype(kept_idx);
grad_subset.coilpos  = grad.coilpos(kept_idx, :);
grad_subset.coilori  = grad.coilori(kept_idx, :);
grad_subset.tra      = grad.tra(kept_idx, kept_idx);

fprintf('Cut: %s\n  → %d sensors removed, %d remaining.\n', ...
    strjoin(set_strs, '  OR  '), numel(removed_idx), numel(kept_idx));
end
