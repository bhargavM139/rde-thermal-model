function dat = CEA(mode, P_c, P_c_u, of, phi, fuel, f_T, f_pct, ox, ox_T, ox_pct, eps_sub, eps_sup, inpfile, runtog, debugCEA) %#ok<INUSD>
% CEA  Stand-in for Phil Piper's "CEA in MATLAB" wrapper (NASA CEA rocket problem).
%
%   dat = CEA(mode,P_c,P_c_u,of,phi,fuel,f_T,f_pct,ox,ox_T,ox_pct,eps_sub,eps_sup,inpfile,runtog,debugCEA)
%
% Same call signature and output format the thesis code expects. Instead of
% running NASA CEA it interpolates tables made by support/gen_tables.py with
% Cantera (equilibrium combustion in an infinite-area combustor, then
% shifting-equilibrium isentropic expansion):
%   fuel 'H2',  ox 'O2(L)'  -> CEA_H2_O2L.mat  (H2 gas at 211.6 K, LOX 90.15 K)
%   fuel 'H2',  ox 'O2'     -> CEA_H2_O2.mat   (gases; fuel T 100-600 K, O2 290 K)
%   fuel 'CH4', ox 'O2'     -> CEA_CH4_O2.mat  (gases; fuel T 250-700 K, O2 290 K)
%
% Output: containers.Map with keys
%   'p' [Pa], 't' [K], 'rho' [kg/m^3], 'cp' [J/(kg K)] (equilibrium), 'cpfr' (frozen cp),
%   'gammas' (isentropic exponent), 'son' [m/s] (equilibrium sound speed),
%   'mach', 'visc' [Pa s], 'k' [W/(m K)], 'prandtl', 'cstar' [m/s], 'o/f', 'mw' [kg/kmol]
% Each value is  numel(P_c) x numel(of) x (1 + numel(eps))
%   station 1       = combustion chamber (M = 0)
%   stations 2..end = requested area ratios (eps_sub subsonic, else eps_sup supersonic)
%
% Limits: equilibrium only ('fz' -> 'eq' with a warning); oxidizer temperature
% fixed at the table value; conductivity uses a unit-Lewis-number equilibrium
% correction; table ranges are printed in the error messages.

persistent TAB
if isempty(TAB), TAB = containers.Map(); end

if ~isempty(mode) && ~strcmpi(mode, 'eq')
    warning('CEA:mode', 'CEA stand-in only supports equilibrium expansion; using ''eq''.');
end
fl = lower(fuel); oxl = lower(ox);
if contains(fl, 'ch4')
    name = 'CH4_O2'; of_st = 2*31.9988/16.0425;
    if contains(oxl, '(l)'), error('CEA stand-in: CH4 is tabulated with gaseous O2 only (got %s).', ox); end
elseif contains(fl, 'h2')
    of_st = 31.9988/(2*2.01588);
    if contains(oxl, '(l)'), name = 'H2_O2L'; else, name = 'H2_O2'; end
else
    error('CEA stand-in: fuel %s not tabulated (H2 or CH4). Add it to gen_tables.py.', fuel);
end
if ~contains(oxl, 'o2'), error('CEA stand-in: oxidizer must be O2 or O2(L) (got %s).', ox); end
if ~isKey(TAB, name)
    folder = fileparts(mfilename('fullpath'));
    S = load(fullfile(folder, ['CEA_' name '.mat']));
    parts = dir(fullfile(folder, ['CEA_' name '_*.mat']));   % large tables are split into parts (_sub, _sup1, ...)
    for p = 1:numel(parts)
        P = load(fullfile(folder, parts(p).name));
        for f = fieldnames(P)', S.(f{1}) = P.(f{1}); end
    end
    TAB(name) = prepTable(S);
end
T = TAB(name);

if abs(ox_T - T.T_ox_K) > 5
    warning('CEA:oxT', 'CEA stand-in: %s table uses T_ox = %.2f K (requested %.1f K).', name, T.T_ox_K, ox_T);
end
if isempty(of), of = of_st ./ phi; end

switch lower(P_c_u)
    case {'psi', 'psia'}, Ppsi = P_c;
    case 'bar',           Ppsi = P_c*1e5/6894.757293168;
    case 'atm',           Ppsi = P_c*101325/6894.757293168;
    case 'pa',            Ppsi = P_c/6894.757293168;
    case 'mpa',           Ppsi = P_c*1e6/6894.757293168;
    otherwise, error('CEA stand-in: unknown pressure unit %s', P_c_u);
end

rng = @(v, g, nm) assert(all(v(:) >= g(1)-1e-9 & v(:) <= g(end)+1e-9), ...
    'CEA stand-in (%s): %s = %s outside table range [%g, %g]', name, nm, mat2str(v, 4), g(1), g(end));
rng(of, T.OF, 'O/F'); rng(Ppsi, T.Pc, 'chamber pressure [psia]'); rng(f_T, T.Tf, 'fuel temperature [K]');

if ~isempty(eps_sub),     eps = eps_sub(:)'; tag = 'sub';
elseif ~isempty(eps_sup), eps = eps_sup(:)'; tag = 'sup';
else,                     eps = [];          tag = '';
end
if ~isempty(eps)
    eg = T.(['eps_' tag]);
    if any(eps < eg(1)-1e-9 | eps > eg(end)+1e-9)
        warning('CEA:epsRange', 'CEA stand-in: area ratio outside [%g, %g]; clamping.', eg(1), eg(end));
    end
    eps = min(max(eps, eg(1)), eg(end));
end

nP = numel(Ppsi); nO = numel(of); nS = 1 + numel(eps);
keys = [T.keys, {'cstar'}];
dat = containers.Map();
for k = 1:numel(keys)
    key = keys{k};
    A = zeros(nP, nO, nS);
    for i = 1:nP
        for j = 1:nO
            if strcmp(key, 'cstar')
                A(i, j, :) = T.F.cstar(of(j), Ppsi(i), f_T);
                continue
            end
            A(i, j, 1) = T.F.(['ch_' key])(of(j), Ppsi(i), f_T);
            if ~isempty(eps)
                n = numel(eps);
                A(i, j, 2:end) = T.F.([tag '_' key])(of(j)*ones(1,n), Ppsi(i)*ones(1,n), f_T*ones(1,n), log(eps));
            end
        end
    end
    dat(key) = A;
end
ofa = zeros(nP, nO, nS);
for j = 1:nO, ofa(:, j, :) = of(j); end
dat('o/f') = ofa;
end

function T = prepTable(S)
% build griddedInterpolants over (O/F, Pc [psia], T_fuel [K], log(eps))
T.OF = S.OF(:)'; T.Pc = S.Pc_psi(:)'; T.Tf = S.T_fuel_K(:)'; T.T_ox_K = S.T_ox_K;
T.eps_sub = S.eps_sub(:)'; T.eps_sup = S.eps_sup(:)';
nO = numel(T.OF); nP = numel(T.Pc); nT = numel(T.Tf);
Tf = T.Tf;
if nT == 1, Tf = [Tf - 50, Tf + 50]; end        % single fuel temperature: make the table flat in T
T.keys = {'t','rho','cp','cpfr','gammas','son','visc','k','prandtl','mach','p','mw'};
flds = [strcat('ch_', T.keys), {'cstar'}];
for k = 1:numel(flds)
    A = reshape(S.(flds{k}), nO, nP, nT);
    if nT == 1, A = cat(3, A, A); end
    T.F.(flds{k}) = griddedInterpolant({T.OF, T.Pc, Tf}, A, 'linear', 'nearest');
end
for tag = {'sub', 'sup'}
    eg = log(T.(['eps_' tag{1}]));
    for k = 1:numel(T.keys)
        A = reshape(S.([tag{1} '_' T.keys{k}]), nO, nP, nT, numel(eg));
        if nT == 1, A = cat(3, A, A); end
        T.F.([tag{1} '_' T.keys{k}]) = griddedInterpolant({T.OF, T.Pc, Tf, eg}, A, 'linear', 'nearest');
    end
end
if nT == 1, T.Tf = Tf; end
end
