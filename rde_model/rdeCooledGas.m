function cooled = rdeCooledGas(propellant, ox_fuel_ratio, pressure, temperature, enthalpy_drop)
% RDECOOLEDGAS  Burned gas after it has lost enthalpy_drop [J/kg] at constant pressure.
%
%   c = rdeCooledGas('CH4/GOX', OF, p [Pa], T [K], drop [J/kg])     p, T: same-size arrays
%
% Finds the new temperature from  h(T_new, p) = h(T, p) - drop  with the same equilibrium
% enthalpy table the wall heat flux uses (support/HEQ_*.mat), so heat released by
% recombination as the gas cools is counted. The other outputs are ratios new/old:
%   temperature [K], and molecular_weight, frozen_heat_capacity, viscosity, density,
%   sound_speed, specific_heat_ratio, characteristic_velocity
% drop = 0 returns the input temperature and ratios of exactly 1.

cooled.temperature = temperature;
if enthalpy_drop > 0
    lookup = @(name, temp) rdeGasEnthalpy(propellant, ox_fuel_ratio, pressure, temp, name);
    target = lookup('h', temperature) - enthalpy_drop;
    low = 250*ones(size(temperature)); high = temperature;
    for iteration = 1:40                             % bisection: h rises steadily with T
        middle = 0.5*(low + high); too_hot = lookup('h', middle) > target;
        high(too_hot) = middle(too_hot); low(~too_hot) = middle(~too_hot);
    end
    cooled.temperature = 0.5*(low + high);
    ratio = @(name) lookup(name, cooled.temperature)./lookup(name, temperature);
else
    ratio = @(name) ones(size(temperature));
end
cooled.molecular_weight = ratio('mw'); cooled.frozen_heat_capacity = ratio('cpfr'); cooled.viscosity = ratio('visc');
cooled.specific_heat_ratio = ratio('gammas');
temperature_ratio = cooled.temperature./temperature;
cooled.density = cooled.molecular_weight./temperature_ratio;                      % ideal gas, same pressure
cooled.sound_speed = sqrt(cooled.specific_heat_ratio./cooled.density);
% c* = sqrt(R T)/Gamma(gamma)
gamma_function = @(g) sqrt(g).*(2./(g + 1)).^((g + 1)./(2*(g - 1)));
if enthalpy_drop > 0
    old_gamma = lookup('gammas', temperature);
    cooled.characteristic_velocity = sqrt(1./cooled.density).*gamma_function(old_gamma)./gamma_function(old_gamma.*cooled.specific_heat_ratio);
else
    cooled.characteristic_velocity = ones(size(temperature));
end
end
