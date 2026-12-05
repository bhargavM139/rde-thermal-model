function props = wallMaterial(name)
% WALLMATERIAL  Temperature-dependent wall properties.
%
%   M = wallMaterial('C110')
%
% Returns a struct with
%   props.conductivity(T)      thermal conductivity [W/(m K)]      (T in K, vectorized)
%   props.heat_capacity(T)     specific heat [J/(kg K)]
%   props.density       density [kg/m^3]
%   props.temp_limit   suggested max gas-side wall temperature [K]
%   props.yield_strength(T)  yield strength [Pa] (approximate)
%   props.youngs_modulus(T), props.thermal_expansion(T), props.ultimate_strength(T), props.poissons_ratio, props.reduction_of_area   stiffness, expansion, strength,
%               Poisson ratio, reduction of area (for thermal stress and fatigue)
%   props.kirchhoff(T)  Kirchhoff transform  int_{20 K}^{T} k dT  [W/m]
%   props.temp_from_kirchhoff(th)  inverse Kirchhoff transform
%
% Conduction through a wall of thickness t carrying flux q with k = k(T):
%     q*t = theta(T_hot) - theta(T_cold)
% which replaces the thesis' single constant k (16.3 W/m-K).
%
% Data are approximate handbook curves (Incropera; NIST cryogenic data;
% manufacturer sheets). Replace them with your supplier's data if you have it.
% Add a new material by adding a case below.

switch upper(strrep(name, ' ', ''))
    case {'C110', 'CU', 'COPPER', 'ETP'}
        % C11000 electrolytic tough pitch copper (~100% IACS, RRR ~50-100)
        table_temps  = [20   40   60   80   100  150  200  250  300  400  500  600  800  1000 1200 1350];
        conductivity_table  = [1200 1100 750  560  490  425  410  400  391  385  379  373  360  345  330  318];
        heat_capacity_table = [7.7  58   135  205  252  322  356  374  385  397  408  417  433  451  468  480];
        yield_table = [293 400 500 600 700 800 900 1000; 69 62 55 45 35 25 18 12];  % annealed C110 yield [MPa] (approximate handbook values)
        mechanical_table = [293 500 700 900 1100; 117 110 100 90 80; 16.5 17.5 18.5 19.5 20.5; 220 180 130 80 40];
        props.poissons_ratio = 0.34; props.reduction_of_area = 0.80;   % annealed ETP copper: reduction of area ~80%
        props.melting_temp = 1356;
        props.density = 8940;
        props.temp_limit = 800;     % softening/creep limit commonly used for copper hot walls
        props.name = 'Copper C110 (ETP)';
    case {'GRCOP-84', 'GRCOP84'}
        table_temps  = [20   100  200  300  400  600  800  1000 1100];
        conductivity_table  = [150  230  270  285  292  302  308  305  300];
        heat_capacity_table = [8    252  356  385  397  417  433  451  460];
        yield_table = [293 500 700 800 900 1000; 200 175 150 135 110 90];
        mechanical_table = [293 500 700 900 1100; 115 110 104 98 92; 17.0 17.6 18.3 19.0 19.7; 400 350 290 220 150];
        props.poissons_ratio = 0.33; props.reduction_of_area = 0.40; props.melting_temp = 1350;
        props.density = 8810;
        props.temp_limit = 1000;
        props.name = 'GRCop-84';
    case {'SS347', '347'}
        table_temps  = [20   100  200  300  400  600  800  1000 1200];
        conductivity_table  = [2.5  9.0  12.5 14.9 16.6 19.8 22.8 25.4 28.0];
        heat_capacity_table = [10   272  402  477  515  557  582  611  640];
        yield_table = [293 500 700 900 1000; 205 170 150 130 115];
        mechanical_table = [293 500 700 900 1100; 196 184 170 157 145; 16.6 17.4 18.2 18.9 19.5; 620 540 470 380 260];
        props.poissons_ratio = 0.30; props.reduction_of_area = 0.60; props.melting_temp = 1670;
        props.density = 7960;
        props.temp_limit = 1000;
        props.name = 'Stainless steel 347';
    case {'INCONEL718', 'IN718', '718'}
        table_temps  = [20   100  200  300  400  600  800  1000 1200];
        conductivity_table  = [2.0  7.1  9.9  11.4 12.8 15.7 18.8 21.9 25.0];
        heat_capacity_table = [10   280  390  435  455  500  540  590  640];
        yield_table = [293 500 700 900 1000; 1030 980 960 900 800];
        mechanical_table = [293 500 700 900 1100; 200 189 178 166 152; 13.0 13.8 14.6 15.4 16.2; 1240 1160 1100 1000 700];
        props.poissons_ratio = 0.29; props.reduction_of_area = 0.30; props.melting_temp = 1600;
        props.density = 8190;
        props.temp_limit = 1000;
        props.name = 'Inconel 718';
    case {'SS316', '316', '316L'}
        % 316 stainless (typical injector plate)
        table_temps  = [20   100  200  300  400  600  800  1000 1200];
        conductivity_table  = [2.5  9.2  12.6 14.6 16.2 19.0 21.9 24.6 27.0];
        heat_capacity_table = [10   272  400  480  515  555  585  610  640];
        yield_table = [293 500 700 900 1000; 205 150 125 110 95];
        mechanical_table = [293 500 700 900 1100; 193 180 168 156 145; 16.0 17.0 18.0 18.8 19.5; 515 470 420 330 220];
        props.poissons_ratio = 0.30; props.reduction_of_area = 0.60; props.melting_temp = 1670;
        props.density = 8000;
        props.temp_limit = 1000;
        props.name = 'Stainless steel 316';
    otherwise
        error('wallMaterial: unknown material "%s". Add it to wallMaterial.m.', name);
end

props.temp_data = table_temps; props.conductivity_data = conductivity_table; props.heat_capacity_data = heat_capacity_table;
mech_at = @(row, temp) interp1(mechanical_table(1,:), mechanical_table(row,:), min(max(temp, mechanical_table(1,1)), mechanical_table(1,end)), 'linear');
props.youngs_modulus     = @(temp) 1e9*mech_at(2, temp);     % Young's modulus [Pa]
props.thermal_expansion = @(temp) 1e-6*mech_at(3, temp);    % thermal expansion [1/K] (secant, from room temperature)
props.ultimate_strength   = @(temp) 1e6*mech_at(4, temp);     % ultimate strength [Pa]
props.yield_strength = @(temp) 1e6*interp1(yield_table(1,:), yield_table(2,:), min(max(temp, yield_table(1,1)), yield_table(1,end)), 'linear');   % [Pa]
% smooth (pchip) curves tabulated every 1 K, evaluated by fast linear lookup
one_kelvin_temps = table_temps(1):1:table_temps(end);
conductivity_interp  = griddedInterpolant(one_kelvin_temps, interp1(table_temps, conductivity_table,  one_kelvin_temps, 'pchip'), 'linear', 'nearest');
heat_capacity_interp = griddedInterpolant(one_kelvin_temps, interp1(table_temps, heat_capacity_table, one_kelvin_temps, 'pchip'), 'linear', 'nearest');
props.conductivity  = @(temp) conductivity_interp(temp);
props.heat_capacity = @(temp) heat_capacity_interp(temp);

% Kirchhoff transform on a fine grid
fine_temps = linspace(table_temps(1), table_temps(end), 4000);
kirchhoff_table = cumtrapz(fine_temps, props.conductivity(fine_temps));
props.kirchhoff      = @(temp) interp1(fine_temps, kirchhoff_table, min(max(temp, fine_temps(1)), fine_temps(end)), 'linear');
props.temp_from_kirchhoff = @(kirchhoff_value)  interp1(kirchhoff_table, fine_temps, min(max(kirchhoff_value, kirchhoff_table(1)), kirchhoff_table(end)), 'linear');
props.temp_range = [table_temps(1) table_temps(end)];
end
