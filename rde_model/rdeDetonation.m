function detonation = rdeDetonation(propellant, ox_fuel_ratio, fill_pressure, fill_temp)
% RDEDETONATION  Chapman-Jouguet detonation of the fresh mixture.
%
%   cj = rdeDetonation('CH4/GOX', OF, p1 [Pa], T1 [K])
%
% Interpolates support/CJ_CH4_O2.mat or CJ_H2_O2.mat (made with Cantera by
% support/gen_tables.py: equilibrium CJ state, frozen von Neumann spike, and
% the equilibrium isentrope of the products from the CJ state down to p_CJ/100).
% The table file stores short names (D, p, T, ...); they are translated to the
% descriptive names below (tableName).
%
% detonation fields (SI):
%   detonation_speed                      CJ detonation speed [m/s]
%   pressure, temperature, density, enthalpy   CJ state
%   gas_speed_behind_wave                 gas speed behind the wave in the lab frame [m/s]
%   sound_speed, specific_heat_ratio, heat_capacity, frozen_heat_capacity, viscosity,
%   conductivity, prandtl_number, molecular_weight   CJ-state properties (equilibrium)
%   von_Neumann_pressure, von_Neumann_temperature    von Neumann spike
%   fresh_density, fresh_sound_speed, fresh_specific_heat_ratio, fresh_gas_constant,
%   fresh_enthalpy                        fresh mixture
%   isentrope.*   products along the isentrope; isentrope.pressure_ratio = p/p_CJ (1 ... 0.01)

persistent table_cache
if isempty(table_cache), table_cache = containers.Map(); end
table_key = cjKey(propellant);
if ~isKey(table_cache, table_key)
    table_file = load(fullfile(fileparts(mfilename('fullpath')), '..', 'support', ['CJ_' table_key '.mat']));
    grid_axes = {table_file.OF(:), log(table_file.p1_Pa(:)), table_file.T1_K(:)};
    table = struct();
    stored_names = fieldnames(table_file);
    for index = 1:numel(stored_names)
        stored_name = stored_names{index};
        if startsWith(stored_name, 'cj_')
            table.(tableName(stored_name(4:end))) = griddedInterpolant(grid_axes, table_file.(stored_name), 'linear', 'nearest');
        elseif startsWith(stored_name, 'iso_') && ~strcmp(stored_name, 'iso_pratio')
            table.isentrope.(tableName(stored_name(5:end))) = table_file.(stored_name);          % 4-D, interpolated column by column below
        end
    end
    table.table_grid = grid_axes; table.table_pressure_ratios = table_file.iso_pratio(:)';
    table.range = [table_file.OF(1) table_file.OF(end); table_file.p1_Pa(1) table_file.p1_Pa(end); table_file.T1_K(1) table_file.T1_K(end)];
    table_cache(table_key) = table;
end
table = table_cache(table_key);

query = [ox_fuel_ratio, fill_pressure, fill_temp];
for dim = 1:3
    if query(dim) < table.range(dim,1) - 1e-9 || query(dim) > table.range(dim,2) + 1e-9
        dim_names = {'O/F', 'fill pressure [Pa]', 'fill temperature [K]'};
        warning('rdeDetonation:range', '%s = %.4g outside CJ table [%.4g, %.4g]; clamped.', ...
            dim_names{dim}, query(dim), table.range(dim,1), table.range(dim,2));
    end
end
clamped_ratio = min(max(ox_fuel_ratio, table.range(1,1)), table.range(1,2));
clamped_log_pressure = log(min(max(fill_pressure, table.range(2,1)), table.range(2,2)));
clamped_temp  = min(max(fill_temp, table.range(3,1)), table.range(3,2));

state_names = setdiff(fieldnames(table), {'isentrope', 'table_grid', 'table_pressure_ratios', 'range'});
for index = 1:numel(state_names)
    detonation.(state_names{index}) = table.(state_names{index})(clamped_ratio, clamped_log_pressure, clamped_temp);
end
% if the fill pressure was clamped, rescale pressures/densities to the actual
% fill pressure (detonation pressure ratios are nearly pressure independent)
pressure_scale = fill_pressure/exp(clamped_log_pressure);
if abs(pressure_scale - 1) > 1e-9
    detonation.pressure = detonation.pressure*pressure_scale; detonation.von_Neumann_pressure = detonation.von_Neumann_pressure*pressure_scale; detonation.density = detonation.density*pressure_scale; detonation.fresh_density = detonation.fresh_density*pressure_scale;
end

isentrope_names = fieldnames(table.isentrope);
for index = 1:numel(isentrope_names)
    isentrope_table = table.isentrope.(isentrope_names{index});
    values = zeros(1, numel(table.table_pressure_ratios));
    for point = 1:numel(table.table_pressure_ratios)
        values(point) = interpn(table.table_grid{1}, table.table_grid{2}, table.table_grid{3}, isentrope_table(:,:,:,point), clamped_ratio, clamped_log_pressure, clamped_temp, 'linear');
    end
    detonation.isentrope.(isentrope_names{index}) = values;
end
detonation.isentrope.pressure_ratio = table.table_pressure_ratios;
detonation.isentrope.pressure   = detonation.pressure*table.table_pressure_ratios;
detonation.isentrope.density = detonation.isentrope.density*pressure_scale;
end

function name = tableName(short)
% the table file's short names -> the model's descriptive names
persistent names
if isempty(names)
    names = containers.Map({'D', 'Pr', 'R1', 'T', 'T_vn', 'a', 'a1', 'cp', 'cpfr', 'gam', 'gam1', 'gammas', 'h', 'h1', 'k', 'mu', 'mw', 'p', 'p_vn', 'prandtl', 'rho', 'rho1', 'son', 't', 'up', 'visc', 'w2'}, {'detonation_speed', 'prandtl_number', 'fresh_gas_constant', 'temperature', 'von_Neumann_temperature', 'sound_speed', 'fresh_sound_speed', 'heat_capacity', 'frozen_heat_capacity', 'specific_heat_ratio', 'fresh_specific_heat_ratio', 'specific_heat_ratio', 'enthalpy', 'fresh_enthalpy', 'conductivity', 'viscosity', 'molecular_weight', 'pressure', 'von_Neumann_pressure', 'prandtl_number', 'density', 'fresh_density', 'sound_speed', 'temperature', 'gas_speed_behind_wave', 'viscosity', 'burned_gas_speed_in_wave_frame'});
end
name = names(short);
end

function table_key = cjKey(propellant)
name = upper(strrep(propellant, ' ', ''));
if startsWith(name, 'CH4'),    table_key = 'CH4_O2';
elseif startsWith(name, 'H2'), table_key = 'H2_O2';
else, error('rdeDetonation: propellant %s not tabulated (CH4/GOX or H2/GOX).', propellant);
end
end
