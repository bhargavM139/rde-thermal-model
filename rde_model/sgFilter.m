function [smoothed, slopes] = sgFilter(time, values, order, window_s)
% SGFILTER  Savitzky-Golay smoothing and first derivative (no toolbox needed).
%
%   [ys, dys] = sgFilter(t, y, order, window_s)
%
% Fits a polynomial of the given order to the points inside a moving window
% of width window_s [s] around each sample and returns the fitted value (ys)
% and slope (dys, per second). Works on uneven time steps. y may have several
% columns (one per thermocouple).

time = time(:); sample_count = numel(time);
if isvector(values), values = values(:); end
smoothed = zeros(size(values)); slopes = smoothed;
half_window = window_s/2;
for sample = 1:sample_count
    window_samples = find(abs(time - time(sample)) <= half_window);
    if numel(window_samples) < order + 2
        [~, nearest] = sort(abs(time - time(sample))); window_samples = sort(nearest(1:min(sample_count, order + 2)));
    end
    offsets = time(window_samples) - time(sample);
    design_matrix = offsets.^(0:order);
    coefficients = design_matrix\values(window_samples, :);                       % least-squares polynomial, centered at t(i)
    smoothed(sample, :) = coefficients(1, :);
    slopes(sample, :) = coefficients(2, :);
end
end
