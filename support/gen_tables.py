"""
Generates the property tables used by the MATLAB stand-ins in support/.

  CEA_<prop>.mat       -> CEA.m            (replaces Phil Piper's NASA-CEA wrapper)
        H2_O2L  : H2 gas + liquid O2 (thesis RL10 / thesis RDE)
        CH4_O2  : gaseous CH4 + gaseous O2
        H2_O2   : gaseous H2 + gaseous O2
  CJ_<prop>.mat        -> rdeDetonation.m  (Chapman-Jouguet detonation, von Neumann
                                            spike, and the product isentrope)
        CH4_O2, H2_O2
  <fluid>_props_table.mat -> refpropm.m    (replaces NIST REFPROP)
        H2, CH4, H2O
  H2O_sat.mat          -> water saturation data (boiling / burnout checks, rdeWaterJacket.m)
  LH2_properties.xls   -> read by the thesis regen code
  RL10EngGeo_2.txt     -> read by RL10Geo.m (approximate RL10 contour)

Requires: python -m pip install cantera CoolProp scipy numpy xlwt
Run:      python gen_tables.py            (everything, a few minutes)
          python gen_tables.py cea cj     (only some parts)

Thermochemistry: Cantera, NASA-9 polynomials from nasa_gas.yaml (200-6000 K);
species = every C/H/O species of GRI-Mech 3.0 that nasa_gas.yaml also has.
Transport: GRI-Mech 3.0 / h2o2.yaml mixture-averaged.  "Equilibrium" thermal
conductivity uses a unit-Lewis-number correction  k_eq = k_frozen*cp_eq/cp_frozen.
Coolant properties: CoolProp (same reference equations of state REFPROP uses).
"""
import numpy as np, cantera as ct, scipy.io as sio, sys, os, time
from scipy.optimize import brentq, minimize_scalar
from concurrent.futures import ProcessPoolExecutor

OUT = os.path.dirname(os.path.abspath(__file__))
W = {'O2': 31.9988e-3}
H_O2L_90K = -12979.0 / W['O2']      # CEA thermo.inp O2(L) at 90.17 K [J/kg]
CP_O2L = 1700.0

# ------------------------------------------------------------------ propellant configurations
CEA_CFG = {
    'H2_O2L': dict(fuel='H2', lox=True, T_f=[211.61], T_ox=90.15,
                   OF=np.round(np.arange(2.5, 8.01, 0.25), 3)),
    'CH4_O2': dict(fuel='CH4', lox=False, T_f=[250.0, 300.0, 400.0, 550.0, 700.0, 900.0], T_ox=290.0,
                   OF=np.round(np.arange(2.0, 6.01, 0.25), 3)),
    'H2_O2':  dict(fuel='H2', lox=False, T_f=[100.0, 200.0, 300.0, 450.0, 600.0, 900.0], T_ox=290.0,
                   OF=np.round(np.arange(2.5, 8.01, 0.25), 3)),
}
CJ_CFG = {
    'CH4_O2': dict(fuel='CH4', OF=np.round(np.arange(2.0, 6.01, 0.5), 3),
                   T1=np.array([250, 300, 400, 500, 600, 700], float)),
    'H2_O2':  dict(fuel='H2', OF=np.round(np.arange(2.5, 8.01, 0.5), 3),
                   T1=np.array([100, 125, 150, 200, 250, 300, 400, 500], float)),
}
PC_PSI = np.array([10, 15, 20, 30, 40, 50, 100, 150, 200, 300, 400, 500, 600, 700, 800, 1000, 1200, 1500], float)
P1_BAR = np.array([0.2, 0.3, 0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 40, 60], float)

_CACHE = {}


def gases(fuel):
    """Thermo phase (NASA-9) and transport phase for the H/O or C/H/O system."""
    key = 'CHO' if fuel == 'CH4' else 'HO'
    if key not in _CACHE:
        nasa = {s.name: s for s in ct.Species.list_from_file('nasa_gas.yaml')}
        TR = ct.Solution('gri30.yaml') if key == 'CHO' else ct.Solution('h2o2.yaml')
        els_ok = {'C', 'H', 'O'} if key == 'CHO' else {'H', 'O'}
        names = [n for n in TR.species_names
                 if n in nasa and set(TR.species(n).composition) <= els_ok]
        G = ct.Solution(thermo='ideal-gas', species=[nasa[n] for n in names])
        idx = np.array([TR.species_index(n) for n in names])
        _CACHE[key] = (G, TR, idx)
    return _CACHE[key]


def h_gas(G, name, T):
    Tref = max(T, 200.0)
    G.TPY = Tref, ct.one_atm, name + ':1'
    return G.enthalpy_mass - (G.cp_mass * (200.0 - T) if T < 200 else 0.0)


def reactant_h(G, fuel, OF, T_f, T_ox, lox):
    y_f, y_o = 1 / (1 + OF), OF / (1 + OF)
    h_o = H_O2L_90K + CP_O2L * (T_ox - 90.17) if lox else h_gas(G, 'O2', T_ox)
    return y_f * h_gas(G, fuel, T_f) + y_o * h_o, '%s:%g, O2:%g' % (fuel, y_f, y_o)


def eq_props(G, TR, idx, P):
    """Equilibrium derivative + transport properties of the current state of G."""
    T, rho, Y0 = G.T, G.density, G.Y.copy()
    s0, cp_fr = G.entropy_mass, G.cp_mass
    dT = max(1.0, 1e-3 * T)
    G.TPY = T + dT, P, Y0; G.equilibrate('TP'); h1 = G.enthalpy_mass
    G.TPY = T - dT, P, Y0; G.equilibrate('TP'); h2 = G.enthalpy_mass
    cp_eq = max((h1 - h2) / (2 * dT), cp_fr)
    dp = 2e-3
    G.TPY = T, P, Y0; G.SP = s0, P * (1 + dp); G.equilibrate('SP'); r1 = G.density
    G.TPY = T, P, Y0; G.SP = s0, P * (1 - dp); G.equilibrate('SP'); r2 = G.density
    gam_s = np.log((1 + dp) / (1 - dp)) / np.log(r1 / r2)
    G.TPY = T, P, Y0
    X = np.zeros(TR.n_species); X[idx] = G.X
    TR.TPX = T, P, X
    mu, k_fr = TR.viscosity, TR.thermal_conductivity
    k_eq = k_fr * cp_eq / cp_fr
    return dict(t=T, rho=rho, cp=cp_eq, cpfr=cp_fr, gammas=gam_s, son=np.sqrt(gam_s * P / rho),
                visc=mu, k=k_eq, prandtl=mu * cp_eq / k_eq, h=G.enthalpy_mass,
                mw=G.mean_molecular_weight, p=P)


# ------------------------------------------------------------------ CEA-style rocket tables
EPS_SUB = np.unique(np.round(np.geomspace(1.0, 15.0, 30), 6))
EPS_SUP = np.unique(np.round(np.geomspace(1.0, 150.0, 50), 6))
CEA_KEYS = ['t', 'rho', 'cp', 'cpfr', 'gammas', 'son', 'visc', 'k', 'prandtl', 'mach', 'p', 'mw']


def cea_case(args):
    fuel, lox, OF, Pc, T_f, T_ox = args
    G, TR, idx = gases(fuel)
    h0, Ystr = reactant_h(G, fuel, OF, T_f, T_ox, lox)
    G.TPY = 3000, Pc, Ystr
    G.HP = h0, Pc
    G.equilibrate('HP')
    s0, Yc, Tc = G.entropy_mass, G.Y.copy(), G.T
    ch = eq_props(G, TR, idx, Pc); ch['mach'] = 0.0

    def state(P):
        G.TPY = Tc, Pc, Yc
        G.SP = s0, P
        G.equilibrate('SP')
        u = np.sqrt(max(2 * (h0 - G.enthalpy_mass), 0.0))
        return G.density * u, u

    Ps = Pc * np.geomspace(1, 1 / 3000.0, 500)[1:]
    flux = np.array([state(P)[0] for P in Ps])
    k = int(np.argmax(flux))
    res = minimize_scalar(lambda lp: -state(np.exp(lp))[0], bounds=(np.log(Ps[k + 1]), np.log(Ps[k - 1])),
                          method='bounded', options={'xatol': 1e-7})
    Pt = np.exp(res.x); Gmax = state(Pt)[0]
    cstar = Pc / Gmax
    eps = Gmax / np.maximum(flux, 1e-300)

    def solve_branch(eps_targets, subsonic):
        mask = Ps > Pt if subsonic else Ps < Pt
        e, lp = eps[mask], np.log(Ps[mask])
        order = np.argsort(e)
        out = {kk: np.zeros(len(eps_targets)) for kk in CEA_KEYS}
        lo, hi = (np.log(Pt), np.log(Ps[0])) if subsonic else (np.log(Ps[-1]), np.log(Pt))
        for j, et in enumerate(eps_targets):
            if et <= 1.0 + 1e-9:
                P = Pt
            else:
                P0 = np.exp(np.interp(np.log(et), np.log(e[order]), lp[order]))
                f = lambda lpp: np.log(Gmax / max(state(np.exp(lpp))[0], 1e-300)) - np.log(et)
                try:
                    P = np.exp(brentq(f, max(lo, np.log(P0) - 0.3), min(hi, np.log(P0) + 0.3), xtol=1e-10))
                except ValueError:
                    P = P0
            flx, u = state(P)
            pr = eq_props(G, TR, idx, P)
            pr['mach'] = u / pr['son']
            for kk in CEA_KEYS:
                out[kk][j] = pr[kk]
        return out

    return ch, solve_branch(EPS_SUB, True), solve_branch(EPS_SUP, False), cstar


def build_cea(pool, name):
    c = CEA_CFG[name]
    OFs, Tfs = c['OF'], np.array(c['T_f'], float)
    cases = [(c['fuel'], c['lox'], of, p * 6894.757293168, tf, c['T_ox'])
             for of in OFs for p in PC_PSI for tf in Tfs]
    t = time.time()
    res = list(pool.map(cea_case, cases, chunksize=2))
    print('CEA %s: %d cases in %.0f s' % (name, len(cases), time.time() - t)); sys.stdout.flush()
    shp = (len(OFs), len(PC_PSI), len(Tfs))
    D = {'OF': OFs, 'Pc_psi': PC_PSI, 'T_fuel_K': Tfs, 'eps_sub': EPS_SUB, 'eps_sup': EPS_SUP,
         'T_ox_K': c['T_ox'], 'fuel': c['fuel'], 'lox': int(c['lox'])}
    for kk in CEA_KEYS:
        D['ch_' + kk] = np.zeros(shp)
        D['sub_' + kk] = np.zeros(shp + (len(EPS_SUB),))
        D['sup_' + kk] = np.zeros(shp + (len(EPS_SUP),))
    D['cstar'] = np.zeros(shp)
    for n, (ch, sb, spb, cstar) in enumerate(res):
        i, rem = divmod(n, shp[1] * shp[2]); j, l = divmod(rem, shp[2])
        for kk in CEA_KEYS:
            D['ch_' + kk][i, j, l] = ch[kk]
            D['sub_' + kk][i, j, l, :] = sb[kk]
            D['sup_' + kk][i, j, l, :] = spb[kk]
        D['cstar'][i, j, l] = cstar
    sio.savemat(os.path.join(OUT, 'CEA_%s.mat' % name), D, do_compression=True)


# ------------------------------------------------------------------ CJ detonation tables
NISEN = 40
ISO_PRATIO = np.geomspace(1, 1 / 100.0, NISEN)


def cj_case(args):
    fuel, OF, p1, T1 = args
    G, TR, idx = gases(fuel)
    y_f = 1 / (1 + OF)
    G.TPY = T1, p1, '%s:%g, O2:%g' % (fuel, y_f, 1 - y_f)
    h1, v1, rho1 = G.enthalpy_mass, 1 / G.density, G.density
    a1 = G.sound_speed; gam1 = G.cp_mass / G.cv_mass
    R1 = ct.gas_constant / G.mean_molecular_weight
    Yfresh = G.Y.copy()

    def hug(vr):
        v2 = vr * v1
        def resid(T2):
            G.TDY = T2, 1 / v2, Yfresh
            G.equilibrate('TV')
            return G.enthalpy_mass - h1 - 0.5 * (G.P - p1) * (v1 + v2)
        T2 = brentq(resid, 1000.0, 7500.0, xtol=1e-6)
        resid(T2)
        return G.P, T2

    def D_of(vr):
        p2, _ = hug(vr)
        return 1e9 if p2 <= p1 else v1 * np.sqrt((p2 - p1) / (v1 - vr * v1))

    r = minimize_scalar(D_of, bounds=(0.3, 0.9), method='bounded', options={'xatol': 1e-7})
    vr, D = r.x, r.fun
    p2, T2 = hug(vr)
    rho2 = G.density
    Ycj, s2 = G.Y.copy(), G.entropy_mass
    cj = eq_props(G, TR, idx, p2)
    w2 = D * vr

    def vn_resid(vrr):
        v2 = vrr * v1
        p2f = p1 + rho1 * D ** 2 * (1 - vrr)
        G.TPY = p2f * v2 / R1, p2f, Yfresh
        return G.enthalpy_mass - h1 - 0.5 * (p2f - p1) * (v1 + v2)
    try:
        vrr = brentq(vn_resid, 0.05, 0.7, xtol=1e-9)
        p_vn = p1 + rho1 * D ** 2 * (1 - vrr); T_vn = p_vn * vrr * v1 / R1
    except ValueError:
        p_vn = T_vn = np.nan

    iso = {k: np.zeros(NISEN) for k in ['p', 't', 'rho', 'h', 'son', 'cp', 'cpfr', 'gammas', 'visc', 'k', 'prandtl', 'mw']}
    for n, P in enumerate(p2 * ISO_PRATIO):
        G.TPY = T2, p2, Ycj
        G.SP = s2, P
        G.equilibrate('SP')
        pr = eq_props(G, TR, idx, P)
        for kk in iso:
            iso[kk][n] = pr[kk]
    return dict(D=D, p=p2, T=T2, rho=rho2, w2=w2, up=D - w2, a=cj['son'], gam=cj['gammas'], cp=cj['cp'],
                cpfr=cj['cpfr'], h=cj['h'], mu=cj['visc'], k=cj['k'], Pr=cj['prandtl'], mw=cj['mw'],
                p_vn=p_vn, T_vn=T_vn, rho1=rho1, a1=a1, gam1=gam1, h1=h1, R1=R1, iso=iso)


def build_cj(pool, name):
    c = CJ_CFG[name]
    OFs, T1s, p1s = c['OF'], c['T1'], P1_BAR * 1e5
    cases = [(c['fuel'], of, p, T) for of in OFs for p in p1s for T in T1s]
    t = time.time()
    res = list(pool.map(cj_case, cases, chunksize=2))
    print('CJ %s: %d cases in %.0f s' % (name, len(cases), time.time() - t)); sys.stdout.flush()
    shp = (len(OFs), len(p1s), len(T1s))
    D = {'OF': OFs, 'p1_Pa': p1s, 'T1_K': T1s, 'iso_pratio': ISO_PRATIO, 'fuel': c['fuel']}
    scal = [k for k in res[0] if k != 'iso']
    for k in scal:
        D['cj_' + k] = np.zeros(shp)
    for k in res[0]['iso']:
        D['iso_' + k] = np.zeros(shp + (NISEN,))
    for n, r in enumerate(res):
        i, rem = divmod(n, shp[1] * shp[2]); j, l = divmod(rem, shp[2])
        for k in scal:
            D['cj_' + k][i, j, l] = r[k]
        for k in r['iso']:
            D['iso_' + k][i, j, l, :] = r['iso'][k]
    sio.savemat(os.path.join(OUT, 'CJ_%s.mat' % name), D, do_compression=True)


# ------------------------------------------------------------------ coolant property tables
FLUIDS = {
    'H2':  ('Hydrogen', np.unique(np.concatenate([np.arange(14.5, 100, 0.25), np.arange(100, 400, 1.0),
                                                  np.arange(400, 1501, 5.0)]))),
    'CH4': ('Methane', np.unique(np.concatenate([np.arange(91.0, 300, 0.5), np.arange(300, 1201, 2.0)]))),
    'H2O': ('Water', np.unique(np.concatenate([np.arange(274.0, 700, 0.5), np.arange(700, 1201, 2.0)]))),
}


def build_fluid(name):
    import CoolProp.CoolProp as CP
    cpname, T = FLUIDS[name]
    P = np.geomspace(1e4, 3e7, 90)
    props = {'D': 'Dmass', 'C': 'Cpmass', 'O': 'Cvmass', 'V': 'viscosity', 'L': 'conductivity',
             'H': 'Hmass', 'S': 'Smass', 'A': 'speed_of_sound'}
    out = {k: np.full((len(T), len(P)), np.nan) for k in props}
    for j, p in enumerate(P):
        for k, pn in props.items():
            try:
                out[k][:, j] = CP.PropsSI(pn, 'T', T, 'P', np.full_like(T, p), cpname)
            except Exception:
                for i, t in enumerate(T):
                    try:
                        out[k][i, j] = CP.PropsSI(pn, 'T', t, 'P', p, cpname)
                    except Exception:
                        pass
    D = {'T_K': T, 'P_kPa': P / 1e3, 'fluid': cpname}
    for k in props:
        D['prop_' + k] = out[k]
    sio.savemat(os.path.join(OUT, '%s_props_table.mat' % name), D, do_compression=True)
    print('%s table done, NaN fraction %.4f' % (name, np.mean(np.isnan(out['D']))))


def build_h2o_sat():
    import CoolProp.CoolProp as CP
    P = np.geomspace(2e4, 21.5e6, 200)
    f = lambda k, Q: np.array([CP.PropsSI(k, 'P', p, 'Q', Q, 'Water') for p in P])
    D = dict(P_kPa=P / 1e3, Tsat=f('T', 0), hf=f('Hmass', 0), hg=f('Hmass', 1), rhof=f('Dmass', 0),
             rhog=f('Dmass', 1), sigma=f('surface_tension', 0))
    sio.savemat(os.path.join(OUT, 'H2O_sat.mat'), D)


def build_lh2_xls():
    import CoolProp.CoolProp as CP, xlwt
    wb = xlwt.Workbook(); ws = wb.add_sheet('LH2 1000 psia')
    hdr = ['T [R]', 'P [psia]', 'rho [lbm/in^3]', 'Cp [Btu/(lbm R)]', 'k [Btu/(in s R)]', 'mu [lbm/(in s)]']
    for c, h in enumerate(hdr):
        ws.write(0, c, h)
    pP = 1000 * 6894.757293168
    for r, tr in enumerate(np.arange(40.0, 1001.0, 5.0), 1):
        tk = tr / 1.8
        row = [tr, 1000.0,
               CP.PropsSI('Dmass', 'T', tk, 'P', pP, 'Hydrogen') / 27679.9047,
               CP.PropsSI('Cpmass', 'T', tk, 'P', pP, 'Hydrogen') / 4186.8,
               CP.PropsSI('conductivity', 'T', tk, 'P', pP, 'Hydrogen') * 1.33747e-5,
               CP.PropsSI('viscosity', 'T', tk, 'P', pP, 'Hydrogen') * 0.0559974]
        for c, v in enumerate(row):
            ws.write(r, c, float(v))
    wb.save(os.path.join(OUT, 'LH2_properties.xls'))


# ------------------------------------------------------------------ RL10 contour
def build_rl10(h_tube=0.30):
    """APPROXIMATE RL10 contour + cooling-tube size from the published dimensions
    quoted in the thesis (Binder's digitized tube data is not in the thesis).
    Tubes: width = local circumference / number of tubes, radial depth h_tube [in]
    (h_tube was tuned so the thesis RL10 regen model gives roughly Binder's
    242 psi jacket pressure drop)."""
    Rc, Rt, x_conv, x_e, eps_e = 5.3666, 2.4495, -9.798, 47.54, 61.09496
    Re = Rt * np.sqrt(eps_e)
    x_short = 14 + 11 / 13
    xc = np.concatenate([np.linspace(x_conv, -2.0, 21), np.linspace(-2.0, 0.0, 26)[1:]])
    rc = Rt + (Rc - Rt) * 0.5 * (1 - np.cos(np.pi * xc / x_conv))
    Rd, th_n, th_e = 0.382 * Rt, np.radians(35.0), np.radians(8.0)
    a = np.linspace(0, th_n, 30)[1:]
    xa, ra = Rd * np.sin(a), Rt + Rd * (1 - np.cos(a))
    xN, rN = xa[-1], ra[-1]
    m1, m2 = np.tan(th_n), np.tan(th_e)
    xQ = (Re - rN + m1 * xN - m2 * x_e) / (m1 - m2); rQ = rN + m1 * (xQ - xN)
    tt = np.linspace(0, 1, 60)[1:]
    xb = (1 - tt) ** 2 * xN + 2 * (1 - tt) * tt * xQ + tt ** 2 * x_e
    rb = (1 - tt) ** 2 * rN + 2 * (1 - tt) * tt * rQ + tt ** 2 * Re
    x = np.concatenate([xc, xa, xb]); r = np.concatenate([rc, ra, rb])
    x[np.argmin(np.abs(x))] = 0.0
    x = np.insert(x, 62, x[61]); r = np.insert(r, 62, r[61])   # RL10Geo deletes row 63
    t_wall = 0.012
    ntube = np.where(x < x_short, 180, 360)
    w = 2 * np.pi * (r + t_wall) / ntube - 2 * t_wall
    per, area = 2 * (w + h_tube), w * h_tube
    with open(os.path.join(OUT, 'RL10EngGeo_2.txt'), 'w') as f:
        f.write('i x_in r_in Per_in A_in2   (APPROXIMATE RL10 contour; see gen_tables.py)\n')
        for i in range(len(x)):
            f.write('%d %.5f %.5f %.6f %.7f\n' % (i + 1, x[i], r[i], per[i], area[i]))


# ------------------------------------------------------------------ gas enthalpy for the wall heat flux
# HEQ_<prop>.mat -> rdeWaveHeatFlux.m / rdeNozzle.m (enthalpy-driven heat transfer)
# h(OF, p, T): enthalpy of the burned gas at temperature T, pressure p.
#   T >= T_FREEZE: full chemical equilibrium (dissociated species included)
#   T <  T_FREEZE: composition frozen at the T_FREEZE equilibrium, then cooled.
#   Below ~1800 K the radicals (O, H, OH) have recombined, and the slow shift/methanation
#   reactions cannot proceed in the microseconds the gas spends in the boundary layer.
# So  h(T_aw) - h(T_wall)  includes the heat released when the dissociated gas recombines
# at the cool wall, which a  cp*(T_aw - T_wall)  driving potential misses.
HW_CFG = {'CH4_O2': dict(fuel='CH4', OF=np.round(np.arange(2.0, 6.01, 0.5), 3)),
          'H2_O2':  dict(fuel='H2',  OF=np.round(np.arange(2.5, 8.01, 0.5), 3))}
HW_P = np.geomspace(1e4, 3e7, 16)
HW_T = np.arange(250.0, 5001.0, 50.0)
T_FREEZE = 1800.0
HW_KEYS = ['h', 'mw', 'cpfr', 'gammas', 'visc']    # the last four are used for gas that has lost heat (rdeCooledGas.m)


def hwall_case(args):
    fuel, OF = args
    G, TR, idx = gases(fuel)
    y_f = 1 / (1 + OF)
    comp = '%s:%g, O2:%g' % (fuel, y_f, 1 - y_f)
    out = np.zeros((len(HW_KEYS), len(HW_P), len(HW_T)))
    for ip, P in enumerate(HW_P):
        G.TPY = T_FREEZE, P, comp; G.equilibrate('TP'); Yfz = G.Y.copy()
        for it, T in enumerate(HW_T):
            if T >= T_FREEZE:
                G.TPY = T, P, comp; G.equilibrate('TP')
                props = eq_props(G, TR, idx, P)
            else:
                G.TPY = T, P, Yfz
                X = np.zeros(TR.n_species); X[idx] = G.X
                TR.TPX = T, P, X
                props = dict(h=G.enthalpy_mass, mw=G.mean_molecular_weight, cpfr=G.cp_mass,
                             gammas=G.cp_mass / G.cv_mass, visc=TR.viscosity)
            out[:, ip, it] = [props[k] for k in HW_KEYS]
    return out


def build_hwall(pool, name):
    c = HW_CFG[name]
    t0 = time.time()
    A = np.stack(list(pool.map(hwall_case, [(c['fuel'], of) for of in c['OF']])), axis=1)
    sio.savemat(os.path.join(OUT, 'HEQ_%s.mat' % name),
                dict(OF=c['OF'], p_Pa=HW_P, T_K=HW_T, T_freeze=T_FREEZE, **dict(zip(HW_KEYS, A))))
    print('HEQ_%s.mat  %s  %.0f s' % (name, A.shape, time.time() - t0))


if __name__ == '__main__':
    what = sys.argv[1:] or ['rl10', 'fluids', 'cea', 'cj', 'hwall']
    if 'rl10' in what:
        build_rl10()
    if 'fluids' in what:
        for f in FLUIDS:
            build_fluid(f)
        build_lh2_xls()
        build_h2o_sat()
    with ProcessPoolExecutor() as pool:
        if 'cea' in what:
            for n in CEA_CFG:
                build_cea(pool, n)
        if 'cj' in what:
            for n in CJ_CFG:
                build_cj(pool, n)
        if 'hwall' in what:
            for n in HW_CFG:
                build_hwall(pool, n)



