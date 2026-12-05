function estimate = rdeTwoTC(time, temps_1, temps_2, depth_1_mm, depth_2_mm, material, window_s)
% RDETWOTC  Surface temperature and heat flux from two thermocouples at
% staggered depths (inverse conduction with a cubic temperature profile).
%
%   R = rdeTwoTC(t, T1, T2, x1_mm, x2_mm, 'C110', window_s)
%
% T1, T2 [K] at depths x1 < x2 below the heated surface (x2/x1 of about 2-3 works well).
% The histories are smoothed and differentiated with a Savitzky-Golay filter.
% Near the surface the temperature is taken as a cubic in depth x that
% satisfies the heat equation dT/dt = alpha*d2T/dx2 at both thermocouples:
%     T(x) = c0 + c1 x + c2 x^2 + c3 x^3
%     c3 = (dT2/dt - dT1/dt)/(6 alpha (x2 - x1)),  c2 = dT1/dt/(2 alpha) - 3 c3 x1
%     c1, c0 from T(x1) = T1 and T(x2) = T2
% Surface temperature T0 = c0 and heat flux into the wall q0 = -k(T0)*c1.
% (alpha and k use temperature-dependent k(T), cp(T).)
%
% Output R: t, T0 [K], q0 [W/m^2], T1s, T2s (smoothed), dT1, dT2 [K/s]

if nargin < 7, window_s = 0.05; end
wall_props = wallMaterial(material);
depth_1 = depth_1_mm/1e3; depth_2 = depth_2_mm/1e3;
[smoothed, rates] = sgFilter(time, [temps_1(:) temps_2(:)], 3, window_s);
smooth_1 = smoothed(:, 1); smooth_2 = smoothed(:, 2); rate_1 = rates(:, 1); rate_2 = rates(:, 2);
diffusivity_1 = wall_props.conductivity(smooth_1)./(wall_props.density*wall_props.heat_capacity(smooth_1));
diffusivity_2 = wall_props.conductivity(smooth_2)./(wall_props.density*wall_props.heat_capacity(smooth_2));
cubic_c3 = (rate_2./diffusivity_2 - rate_1./diffusivity_1)/(6*(depth_2 - depth_1));        % uses local alpha at each TC
cubic_c2 = rate_1./(2*diffusivity_1) - 3*cubic_c3*depth_1;
cubic_c1 = (smooth_2 - smooth_1 - cubic_c2*(depth_2^2 - depth_1^2) - cubic_c3*(depth_2^3 - depth_1^3))/(depth_2 - depth_1);
cubic_c0 = smooth_1 - cubic_c1*depth_1 - cubic_c2*depth_1^2 - cubic_c3*depth_1^3;
estimate.time = time(:); estimate.surface_temperature = cubic_c0; estimate.surface_heat_flux = -wall_props.conductivity(cubic_c0).*cubic_c1;
estimate.smoothed_temp_1 = smooth_1; estimate.smoothed_temp_2 = smooth_2; estimate.heating_rate_1 = rate_1; estimate.heating_rate_2 = rate_2;
end
