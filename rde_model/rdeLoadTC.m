function data = rdeLoadTC(file, thermocouple_depths_mm, thermocouple_position_mm, burn_time_s, units, t_ignition)
% RDELOADTC  Read a thermocouple CSV for rdeCalibrate.
%
%   data = rdeLoadTC('test3.csv', [2 5], 9.0, 0.5, 'F')
%   data = rdeLoadTC('test3.csv', [2 5], 9.0, 0.5, 'F', 12.34)   % ignition at t = 12.34 s
%
% CSV layout: first column time [s], then one column per thermocouple, in the
% same order as thermocouple_depths_mm. A header row is fine. units: 'K', 'C' or 'F'.
% t_ignition (optional) is subtracted so that t = 0 is ignition.

if nargin < 5, units = 'K'; end
if nargin < 6, t_ignition = 0; end
raw = readmatrix(file);
raw = raw(all(isfinite(raw(:, 1)), 2), :);
time = raw(:, 1) - t_ignition;
temps = raw(:, 2:end);
switch upper(units)
    case 'K'
    case 'C', temps = temps + 273.15;
    case 'F', temps = (temps + 459.67)/1.8;
    otherwise, error('rdeLoadTC: units must be K, C or F');
end
if size(temps, 2) ~= numel(thermocouple_depths_mm)
    error('rdeLoadTC: %d TC columns but %d depths given.', size(temps, 2), numel(thermocouple_depths_mm));
end
after_ignition = time >= 0;
data = struct('time', time(after_ignition), 'temperature', temps(after_ignition, :), 'thermocouple_depths_mm', thermocouple_depths_mm(:)', 'thermocouple_position_mm', thermocouple_position_mm, 'burn_time_s', burn_time_s);
end
