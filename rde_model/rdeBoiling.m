function water = rdeBoiling(pressure, bulk_enthalpy, mass_flux, hydraulic_diameter)
% RDEBOILING  Boiling limits of water in a cooling passage (used by rdeWaterJacket and rdeRegen).
%
%   w = rdeBoiling(P [kPa], h_bulk [J/kg], G [kg/m^2 s], Dh [m])
%
%   w.boiling_temp            saturation temperature [K]
%   w.nucleate_wall_temp(q)   water-side wall temperature in subcooled nucleate boiling, Thom (1966):
%                                 T_sat + 22.65*(q/1e6)^0.5*exp(-P/8.7 MPa)
%   w.burnout_heat_flux       critical heat flux (CHF) [W/m^2], Hall & Mudawar (2000) Part II, outlet
%                             (local) conditions form:
%                                 G*h_fg*0.0722*We^-0.312*(rho_f/rho_g)^-0.644*(1 - 0.900*(rho_f/rho_g)^0.724*x)
%                             Fitted to uniformly heated tubes: 0.25-15 mm, 300-30000 kg/m^2 s, 1-200 bar, x < 0.
%                             RMS error 28%, so keep q well below it (margin of 1.5-2). 0 once the water
%                             itself is far enough past boiling that the formula goes negative.
%   w.film_coefficient        heat-transfer coefficient once a VAPOR FILM covers the wall (q above CHF)
%                             [W/m^2 K], on (T_wall - T_sat), Dougall & Rohsenow (1963):
%                                 Nu_g = 0.023*(G*Dh/mu_g*(x + (rho_g/rho_f)*(1 - x)))^0.8*Pr_g^0.4
%                             Rough for subcooled water; used only to show the wall overheats.
%   w.in_range                false outside the CHF formula's data range
%
% Above the critical pressure (22.06 MPa) water does not boil: boiling_temp = burnout_heat_flux = Inf.

persistent table
if isempty(table), table = load(fullfile(fileparts(mfilename('fullpath')), '..', 'support', 'H2O_sat.mat')); end
if pressure > 22064
    water = struct('boiling_temp', Inf, 'nucleate_wall_temp', @(q) Inf, 'burnout_heat_flux', Inf, 'film_coefficient', NaN, 'in_range', true);
    return
end
log_pressure = log(min(max(pressure, table.P_kPa(1)), table.P_kPa(end)));
saturation = @(name) interp1(log(table.P_kPa(:)), table.(name)(:), log_pressure, 'linear');
liquid_enthalpy = saturation('hf'); latent_heat = saturation('hg') - liquid_enthalpy;
liquid_density = saturation('rhof'); vapor_density = saturation('rhog');
quality = (bulk_enthalpy - liquid_enthalpy)/latent_heat;
weber = mass_flux^2*hydraulic_diameter/(liquid_density*saturation('sigma'));

boiling_temp = saturation('Tsat');
water.boiling_temp = boiling_temp;
water.nucleate_wall_temp = @(q) boiling_temp + 22.65*sqrt(max(q, 0)/1e6)*exp(-pressure/8.7e3);
water.burnout_heat_flux = max(mass_flux*latent_heat*0.0722*weber^-0.312*(liquid_density/vapor_density)^-0.644 ...
    *(1 - 0.900*(liquid_density/vapor_density)^0.724*quality), 0);
[viscosity, conductivity, heat_capacity] = refpropm('VLC', 'T', boiling_temp + 30, 'P', pressure, 'water.fld');     % vapor in the film
flow_quality = min(max(quality, 0), 1);
film_reynolds = mass_flux*hydraulic_diameter/viscosity*(flow_quality + vapor_density/liquid_density*(1 - flow_quality));
water.film_coefficient = 0.023*film_reynolds^0.8*(viscosity*heat_capacity/conductivity)^0.4*conductivity/hydraulic_diameter;
water.in_range = hydraulic_diameter >= 0.25e-3 && hydraulic_diameter <= 15e-3 && mass_flux >= 300 && mass_flux <= 30000 && pressure >= 100 && pressure <= 20000 && quality < 0;
end
