function enthalpy = rdeGasEnthalpy(propellant, ox_fuel_ratio, pressure, temperature, property)
% RDEGASENTHALPY  Enthalpy of the burned gas [J/kg], chemical energy included.
%
%   h = rdeGasEnthalpy('CH4/GOX', OF, p [Pa], T [K])     p, T: same-size arrays or scalars
%
% Interpolates support/HEQ_CH4_O2.mat or HEQ_H2_O2.mat (made with Cantera by
% support/gen_tables.py 'hwall'): full chemical equilibrium above 1800 K, and below
% it the 1800 K composition cooled without further reaction (radicals recombined,
% slow shift/methanation frozen). Differences h(T1) - h(T2) are what matter; they
% include the heat released when dissociated gas recombines at a cool wall.
%
% Optional 5th input: another property of the same gas instead of the enthalpy, 'mw' [kg/kmol],
% 'cpfr' (frozen cp), 'gammas' (isentropic exponent) or 'visc' [Pa s]; used by rdeCooledGas.

if nargin < 5, property = 'h'; end
persistent table_cache
if isempty(table_cache), table_cache = containers.Map(); end
name = upper(strrep(propellant, ' ', ''));
if startsWith(name, 'CH4'), table_key = 'CH4_O2'; elseif startsWith(name, 'H2'), table_key = 'H2_O2';
else, error('rdeGasEnthalpy: propellant %s not tabulated.', propellant);
end
if ~isKey(table_cache, table_key)
    table_file = load(fullfile(fileparts(mfilename('fullpath')), '..', 'support', ['HEQ_' table_key '.mat']));
    for name_cell = {'h', 'mw', 'cpfr', 'gammas', 'visc'}
        table.interpolant.(name_cell{1}) = griddedInterpolant({table_file.OF(:), log(table_file.p_Pa(:)), table_file.T_K(:)}, table_file.(name_cell{1}), 'linear', 'nearest');
    end
    table.ox_fuel_ratio = [table_file.OF(1) table_file.OF(end)]; table.pressure = [table_file.p_Pa(1) table_file.p_Pa(end)]; table.temperature = [table_file.T_K(1) table_file.T_K(end)];
    table_cache(table_key) = table;
end
table = table_cache(table_key);
if isscalar(pressure) && ~isscalar(temperature), pressure = pressure*ones(size(temperature)); end
if isscalar(temperature) && ~isscalar(pressure), temperature = temperature*ones(size(pressure)); end
ratio = min(max(ox_fuel_ratio, table.ox_fuel_ratio(1)), table.ox_fuel_ratio(2))*ones(size(temperature));
log_pressure = log(min(max(pressure, table.pressure(1)), table.pressure(2)));
clamped_temp = min(max(temperature, table.temperature(1)), table.temperature(2));
enthalpy = table.interpolant.(property)(ratio, log_pressure, clamped_temp);
end
