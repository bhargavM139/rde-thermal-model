function study = rdeMonteCarlo(inputs, uncertain_inputs, run_count, evaluate, seed)
% RDEMONTECARLO  Spread of the results when every uncertain input varies at once.
%
%   S = rdeMonteCarlo(inputs, spec, 200, evaluate)          evaluate: runRDE results -> row of numbers
%   S = rdeMonteCarlo(inputs, spec, 200, evaluate, seed)    same seed = same samples
%
% spec = {name, kind, low, high; ...}. Nested inputs use a dot ('jacket.wall_thickness_mm').
%   'uniform'     anywhere between low and high
%   'loguniform'  same, on a log scale (for factors)
%   'integer'     whole numbers from low to high
%   'percent'     low..high percent around the value in `inputs`
%
% Latin hypercube sampling: each input's range is cut into run_count equal slices and every slice is
% used once, so a few hundred runs cover it evenly.
%
% S.samples, S.outputs     one row per run (NaN outputs: that run failed; see S.failures)
% S.rank_correlation       Spearman, inputs x outputs: +1/-1 = this input alone sets the ranking, 0 = no effect
% S.percentiles            5th, 50th and 95th percentile of each output
% rdeUncertainty is the one-at-a-time version of this study.

if nargin < 5, seed = 1; end
stream = RandStream('twister', 'Seed', seed); input_count = size(uncertain_inputs, 1);
study.uncertain_inputs = uncertain_inputs; study.samples = zeros(run_count, input_count); study.failures = {};
for k = 1:input_count
    [~, slice] = sort(rand(stream, run_count, 1)); share = (slice - rand(stream, run_count, 1))/run_count;
    [kind, low, high] = uncertain_inputs{k, 2:4};
    switch kind
        case 'uniform',    values = low + share*(high - low);
        case 'loguniform', values = low*(high/low).^share;
        case 'integer',    values = min(low + floor(share*(high - low + 1)), high);
        case 'percent',    values = getInput(inputs, uncertain_inputs{k, 1})*(1 + (low + share*(high - low))/100);
        otherwise, error('rdeMonteCarlo: unknown kind ''%s''.', kind);
    end
    study.samples(:, k) = values;
end
for run = 1:run_count
    trial = inputs;
    for k = 1:input_count, trial = setInput(trial, uncertain_inputs{k, 1}, study.samples(run, k)); end
    try
        row = evaluate(runRDE(trial));
    catch problem
        study.failures{end+1} = sprintf('run %d: %s', run, problem.message); row = NaN;
    end
    if run == 1 || (size(study.outputs, 2) == 1 && all(isnan(study.outputs))), study.outputs = nan(run_count, numel(row)); end
    study.outputs(run, :) = row;
end
good = all(~isnan(study.outputs), 2);
study.rank_correlation = corr0(ranks(study.samples(good, :)), ranks(study.outputs(good, :)));
study.percentiles = quantile0(study.outputs(good, :), [0.05 0.5 0.95]);
end

function value = getInput(inputs, name)
path = strsplit(name, '.'); value = getfield(inputs, path{:}); %#ok<GFLD>
end

function inputs = setInput(inputs, name, value)
path = strsplit(name, '.'); inputs = setfield(inputs, path{:}, value); %#ok<SFLD>
end

function r = ranks(values)                                    % ties share their average rank
r = zeros(size(values));
for column = 1:size(values, 2)
    [~, ~, group] = unique(values(:, column)); counts = accumarray(group, 1); last = cumsum(counts);
    r(:, column) = last(group) - (counts(group) - 1)/2;
end
end

function r = corr0(a, b)
a = a - mean(a, 1); b = b - mean(b, 1); r = (a'*b)./max(sqrt(sum(a.^2, 1))'*sqrt(sum(b.^2, 1)), eps);
end

function q = quantile0(values, levels)
values = sort(values, 1); n = size(values, 1); q = nan(numel(levels), size(values, 2));
for column = 1:size(values, 2), q(:, column) = interp1(((1:n) - 0.5)/n, values(:, column), levels, 'linear', 'extrap'); end
end
