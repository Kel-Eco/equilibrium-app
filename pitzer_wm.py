"""Extended Pitzer model (Pitzer 1991 with the Archer/Clegg C(1) term and unsymmetrical mixing)
with the Waters & Millero (2013) artificial-seawater parameter set as amended by
Humphreys et al. (2022), Marine Chemistry 244, 104095, Supporting Information Tables S6-S13, S17.

Everything here is at 25 C. It is checked against the program-verification values in SI Table S21.
Species: H+, Na+, K+, Mg2+, Ca2+, MgOH+ / Cl-, SO4 2-, HSO4-, OH-.
"""
import math
from scipy.integrate import quad
from scipy.optimize import brentq

M_W = 0.01801528
B = 1.2

CHARGE = {"H": 1, "Na": 1, "K": 1, "Mg": 2, "Ca": 2, "MgOH": 1, "Cl": -1, "SO4": -2, "HSO4": -1, "OH": -1}
CATIONS = ["H", "Na", "K", "Mg", "Ca", "MgOH"]
ANIONS = ["Cl", "SO4", "HSO4", "OH"]


def A_phi(T):
    """Debye-Hueckel osmotic slope, W&M Table S6 (Eq. 1 form); 0.391475 at 298.15 K."""
    return (0.336901532 - 6.32100430e-4 * T + 9.14252359 / T - 1.35143986e-2 * math.log(T)
            + 2.26089488e-3 / (T - 263) + 1.92118597e-6 * T**2 + 45.2586464 / (680 - T))


# ---- cation-anion parameters at 25 C (SI Table S17). C0 is the scaled C = Cphi/(2 sqrt|zc za|).
def _b(b0, b1, C0=0.0, b2=0.0, C1=0.0, a1=2.0, a2=12.0, om=2.5):
    return dict(b0=b0, b1=b1, b2=b2, C0=C0, C1=C1, a1=a1, a2=a2, om=om)


BIN = {
    ("Ca", "Cl"): _b(0.30532, 1.70813, 0.0008281),
    ("Ca", "HSO4"): _b(0.2145, 2.53, 0.0),
    ("Ca", "OH"): _b(-0.1747, -0.2303, b2=-5.72),
    ("Ca", "SO4"): _b(0.2, 3.1973, b2=-54.24, a1=1.4),
    ("H", "Cl"): _b(0.17567, 0.29779, 0.0006847),
    ("H", "HSO4"): _b(0.2959, 0.40048, -0.0056579, C1=-0.40936, om=2.5),
    ("H", "SO4"): _b(-0.00839, 0.31473, 0.0101923, C1=-0.32366, om=2.5),
    ("K", "Cl"): _b(0.04808, 0.21802, -0.000394),
    ("K", "HSO4"): _b(-0.0003, 0.1735),
    ("K", "OH"): _b(0.1298, 0.32, 0.00205),
    ("K", "SO4"): _b(0.0, 0.6179, 0.0032367, a1=1.4),
    ("Mg", "Cl"): _b(0.35109, 1.65119, 0.0022677),
    ("Mg", "HSO4"): _b(0.40692, 1.6466, 0.024293, C1=-0.12719, om=1.0),
    ("Mg", "SO4"): _b(0.21499, 3.3646, 0.0069925, b2=-32.743, a1=1.4),
    ("MgOH", "Cl"): _b(-0.1, 1.658),
    ("Na", "Cl"): _b(0.07536, 0.27703, 0.0014079),
    ("Na", "HSO4"): _b(0.0671, 0.38264, -0.0019528),
    ("Na", "OH"): _b(0.08639, 0.253, 0.0020513),
    ("Na", "SO4"): _b(-0.01727, 0.7534, 0.0041525, a1=1.4),
}

# ---- mixture parameters at 25 C (SI Tables S12, S13). Keys are sorted tuples.
def _k(*x):
    return tuple(sorted(x))


THETA = {_k(*k): v for k, v in {
    ("Ca", "H"): 0.0612, ("Ca", "K"): 0.032, ("Ca", "Mg"): 0.007, ("Ca", "Na"): 0.07,
    ("H", "K"): 0.005, ("H", "Mg"): 0.062, ("H", "Na"): 0.0306, ("K", "Na"): -0.012, ("Mg", "Na"): 0.07,
    ("Cl", "HSO4"): -0.006, ("Cl", "OH"): -0.05, ("Cl", "SO4"): 0.02, ("OH", "SO4"): -0.013,
}.items()}   # theta(HSO4,SO4) = 0 by convention (redundant: they are in equilibrium)

PSI = {_k(*k): v for k, v in {
    ("Ca", "H", "Cl"): -0.015, ("Ca", "K", "Cl"): -0.025, ("Ca", "Mg", "Cl"): -0.012,
    ("Ca", "Mg", "SO4"): 0.024, ("Ca", "Na", "Cl"): -0.007, ("Ca", "Na", "SO4"): -0.055,
    ("H", "K", "Cl"): -0.011, ("H", "K", "HSO4"): -0.0265, ("H", "K", "SO4"): 0.197,
    ("H", "Mg", "Cl"): -0.011, ("H", "Mg", "HSO4"): -0.027079, ("H", "Mg", "SO4"): -0.047368,
    ("H", "Na", "Cl"): -0.004, ("H", "Na", "HSO4"): -0.0129,
    ("K", "Mg", "Cl"): -0.022, ("K", "Mg", "SO4"): -0.048, ("K", "Na", "Cl"): -0.0018,
    ("K", "Na", "SO4"): -0.01, ("Mg", "MgOH", "Cl"): 0.028, ("Mg", "Na", "Cl"): -0.012,
    ("Mg", "Na", "SO4"): -0.015,
    ("Cl", "HSO4", "H"): 0.013, ("Cl", "HSO4", "Na"): -0.006, ("Cl", "OH", "Ca"): -0.025,
    ("Cl", "OH", "K"): -0.006, ("Cl", "OH", "Na"): -0.006, ("Cl", "SO4", "Ca"): -0.018,
    ("Cl", "SO4", "Mg"): -0.004, ("Cl", "SO4", "Na"): 0.0014, ("HSO4", "SO4", "K"): -0.0677,
    ("HSO4", "SO4", "Mg"): -0.078418, ("HSO4", "SO4", "Na"): -0.0094, ("OH", "SO4", "Mg"): -0.05,
    ("OH", "SO4", "Na"): -0.009,
}.items()}


# ---- special functions
def _g(x):
    return 2 * (1 - (1 + x) * math.exp(-x)) / x**2 if x > 1e-8 else 1.0


def _gp(x):
    return -2 * (1 - (1 + x + x * x / 2) * math.exp(-x)) / x**2 if x > 1e-8 else 0.0


def _h(x):
    """h(x) = [6 - (6 + 6x + 3x^2 + x^3) e^-x] / x^4, the integral of t^3 e^-t over x^4."""
    return (6 - (6 + 6 * x + 3 * x * x + x**3) * math.exp(-x)) / x**4 if x > 1e-3 else 1 / 4 - x / 5


def _J(x):
    """Pitzer (1975) integral for unsymmetrical mixing, J(x) = (1/x) int_0^inf {1 - exp[-(x/y) e^-y]} y^2 dy."""
    f = lambda y: (1 - math.exp(-(x / y) * math.exp(-y))) * y * y if y > 0 else 0.0
    v = quad(f, 0, 60, limit=200, epsabs=1e-13, epsrel=1e-12)[0]
    return v / x


def _Jp(x):
    f = lambda y: y * math.exp(-y) * math.exp(-(x / y) * math.exp(-y)) if y > 0 else 0.0
    v = quad(f, 0, 60, limit=200, epsabs=1e-13, epsrel=1e-12)[0]
    return -_J(x) / x + v / x


def etheta(zi, zj, I, Ap):
    """Unsymmetrical mixing terms E-theta and its derivative for ions of the same sign, different charge."""
    if zi == zj:
        return 0.0, 0.0
    sI = math.sqrt(I)
    xij, xii, xjj = (6 * zi * zj * Ap * sI, 6 * zi * zi * Ap * sI, 6 * zj * zj * Ap * sI)
    Jij, Jii, Jjj = _J(xij), _J(xii), _J(xjj)
    Et = zi * zj / (4 * I) * (Jij - Jii / 2 - Jjj / 2)
    Etp = -Et / I + zi * zj / (8 * I * I) * (xij * _Jp(xij) - xii * _Jp(xii) / 2 - xjj * _Jp(xjj) / 2)
    return Et, Etp


def compute(m, T=298.15, use_etheta=True):
    """m: {species: molality}. Returns ln_gamma dict, phi, ionic strength and water activity."""
    sp = [s for s in m if m[s] > 0]
    cats = [s for s in sp if CHARGE[s] > 0]
    ans = [s for s in sp if CHARGE[s] < 0]
    z = CHARGE
    I = 0.5 * sum(m[s] * z[s] ** 2 for s in sp)
    Z = sum(m[s] * abs(z[s]) for s in sp)
    sI = math.sqrt(I)
    Ap = A_phi(T)

    Bg, Bp, Bphi, C, Cp, Cphi = {}, {}, {}, {}, {}, {}
    for c in cats:
        for a in ans:
            p = BIN.get((c, a))
            if p is None:
                Bg[c, a] = Bp[c, a] = Bphi[c, a] = C[c, a] = Cp[c, a] = Cphi[c, a] = 0.0
                continue
            x1, x2, xw = p["a1"] * sI, p["a2"] * sI, p["om"] * sI
            Bg[c, a] = p["b0"] + p["b1"] * _g(x1) + p["b2"] * _g(x2)
            Bp[c, a] = (p["b1"] * _gp(x1) + p["b2"] * _gp(x2)) / I
            Bphi[c, a] = p["b0"] + p["b1"] * math.exp(-x1) + p["b2"] * math.exp(-x2)
            C[c, a] = p["C0"] + 4 * p["C1"] * _h(xw)
            Cp[c, a] = 2 * p["C1"] * (math.exp(-xw) - 4 * _h(xw)) / I
            Cphi[c, a] = p["C0"] + p["C1"] * math.exp(-xw)

    def phi_ij(i, j):
        """Returns Phi, Phi', Phi^phi for a pair of like-signed ions."""
        th = THETA.get(_k(i, j), 0.0)
        if use_etheta:
            Et, Etp = etheta(z[i], z[j], I, Ap)
        else:
            Et = Etp = 0.0
        return th + Et, Etp, th + Et + I * Etp

    pairs_c = [(cats[i], cats[j]) for i in range(len(cats)) for j in range(i + 1, len(cats))]
    pairs_a = [(ans[i], ans[j]) for i in range(len(ans)) for j in range(i + 1, len(ans))]
    PH = {pr: phi_ij(*pr) for pr in pairs_c + pairs_a}

    def Phi(i, j):
        return PH[(i, j)] if (i, j) in PH else PH[(j, i)]

    f_dh = -Ap * (sI / (1 + B * sI) + (2 / B) * math.log(1 + B * sI))
    F = f_dh + sum(m[c] * m[a] * Bp[c, a] for c in cats for a in ans)
    F += (Z / 2) * sum(m[c] * m[a] * Cp[c, a] for c in cats for a in ans)
    F += sum(m[i] * m[j] * PH[(i, j)][1] for (i, j) in pairs_c + pairs_a)
    cC = sum(m[c] * m[a] * C[c, a] for c in cats for a in ans)

    psi = lambda *x: PSI.get(_k(*x), 0.0)
    lng = {}
    for M in cats:
        s = z[M] ** 2 * F + sum(m[a] * (2 * Bg[M, a] + Z * C[M, a]) for a in ans)
        for c in cats:
            if c != M:
                s += m[c] * (2 * Phi(M, c)[0] + sum(m[a] * psi(M, c, a) for a in ans))
        for (a1_, a2_) in pairs_a:
            s += m[a1_] * m[a2_] * psi(M, a1_, a2_)
        lng[M] = s + abs(z[M]) * cC
    for X in ans:
        s = z[X] ** 2 * F + sum(m[c] * (2 * Bg[c, X] + Z * C[c, X]) for c in cats)
        for a in ans:
            if a != X:
                s += m[a] * (2 * Phi(X, a)[0] + sum(m[c] * psi(X, a, c) for c in cats))
        for (c1_, c2_) in pairs_c:
            s += m[c1_] * m[c2_] * psi(c1_, c2_, X)
        lng[X] = s + abs(z[X]) * cC

    osm = -Ap * I**1.5 / (1 + B * sI)
    osm += sum(m[c] * m[a] * (Bphi[c, a] + Z * Cphi[c, a]) for c in cats for a in ans)
    for (i, j) in pairs_c:
        osm += m[i] * m[j] * (PH[(i, j)][2] + sum(m[a] * psi(i, j, a) for a in ans))
    for (i, j) in pairs_a:
        osm += m[i] * m[j] * (PH[(i, j)][2] + sum(m[c] * psi(i, j, c) for c in cats))
    phi = 1 + 2 * osm / sum(m[s] for s in sp)
    return {"ln_gamma": lng, "phi": phi, "I": I, "a_w": math.exp(-phi * M_W * sum(m[s] for s in sp))}


# ---- equilibrium constants (molality basis), W&M Table S6
def K_HSO4(T):
    log10_assoc = (-562.69486 - 0.2477538 * T + 13273.75 / T + 102.5154 * math.log(T) + 0.0001117033 * T**2)
    return 10 ** (-log10_assoc)          # dissociation constant HSO4- = H+ + SO4 2-


def K_w(T):
    return math.exp(148.9802 - 13847.26 / T - 23.6521 * math.log(T))


def K_MgOH(T):
    return math.exp(8.9108 - 1155 / T)   # formation constant Mg2+ + OH- = MgOH+


def speciate(Na, Mg, Ca, K, Cl, SO4, H_total, T=298.15, use_etheta=True):
    """Artificial-seawater speciation with the HSO4-, water and MgOH+ equilibria."""
    Kd, Kw, Kf = K_HSO4(T), K_w(T), K_MgOH(T)
    lng = {s: 0.0 for s in CHARGE}
    a_w = 1.0
    for _ in range(300):
        g = {s: math.exp(v) for s, v in lng.items()}

        def species(mH):
            mOH = Kw * a_w / (mH * g["H"] * g["OH"])
            Q = Kf * mOH * g["Mg"] * g["OH"] / g["MgOH"]
            mMgOH = Mg * Q / (1 + Q)
            R = Kd * g["HSO4"] / (mH * g["H"] * g["SO4"])
            return {"H": mH, "OH": mOH, "Na": Na, "K": K, "Ca": Ca, "Cl": Cl,
                    "Mg": Mg - mMgOH, "MgOH": mMgOH,
                    "HSO4": SO4 / (1 + R), "SO4": SO4 * R / (1 + R)}

        def proton(mH):
            s = species(mH)
            return s["H"] + s["HSO4"] - s["MgOH"] - s["OH"] - H_total

        mH = brentq(proton, 1e-14, 5.0, xtol=1e-18, rtol=1e-13)
        m = species(mH)
        res = compute({s: v for s, v in m.items() if v > 1e-16}, T, use_etheta)
        new = {s: res["ln_gamma"].get(s, lng[s]) for s in lng}
        delta = max(abs(new[s] - lng[s]) for s in lng)
        lng = {s: 0.5 * lng[s] + 0.5 * new[s] for s in lng}
        a_w = res["a_w"]
        if delta < 1e-11:
            break
    g = {s: math.exp(v) for s, v in lng.items()}
    return {"m": m, "gamma": g, "phi": res["phi"], "a_w": a_w, "I": res["I"],
            "pH_free": -math.log10(m["H"]), "pH_total": -math.log10(m["H"] + m["HSO4"])}


# ---- program verification against SI Table S21 (25 C)
BASE = dict(Na=0.4861818, Mg=0.05474020, Ca=0.01075004, K=0.01058004, Cl=0.5692021, SO4=0.02927011)
REF = {
    "neutral": dict(H_total=0.0, Na=BASE["Na"], phi=0.90407, aw=0.98127, mH=1.9766e-07, mOH=1.1967e-07,
                    mHSO4=5.7143e-08, mMgOH=1.3513e-07,
                    g=dict(H=0.73012, Ca=0.19373, Cl=0.69135, K=0.58970, Mg=0.20544, Na=0.63828,
                           SO4=0.10045, OH=0.57522, HSO4=0.70719, MgOH=0.88222)),
    "acidified": dict(H_total=0.04, Na=0.44618, phi=0.91164, aw=0.98123, mH=0.032937, mOH=7.1903e-13,
                      mHSO4=0.0070633, mMgOH=8.1105e-13, mSO4=0.02221,
                      g=dict(H=0.73473, Ca=0.19861, Cl=0.69925, K=0.59088, Mg=0.20871, Na=0.64093,
                             SO4=0.09927, OH=0.57092, HSO4=0.71929, MgOH=0.89047)),
}


def verify(use_etheta=True):
    print(f"A_phi(298.15) = {A_phi(298.15):.6f}  (evaluated from the Table S6 equation; no tabulated value was checked)")
    print(f"K(HSO4-) = {K_HSO4(298.15):.5f} (expect 0.0105),  Kw = {K_w(298.15):.4e}")
    for name, ref in REF.items():
        r = speciate(ref["Na"], BASE["Mg"], BASE["Ca"], BASE["K"], BASE["Cl"], BASE["SO4"],
                     ref["H_total"], use_etheta=use_etheta)
        print(f"\n== {name} (E-theta {'on' if use_etheta else 'off'})")
        print(f"phi   calc {r['phi']:.5f}  ref {ref['phi']:.5f}   a_w calc {r['a_w']:.5f} ref {ref['aw']:.5f}")
        print(f"m(H)  calc {r['m']['H']:.4e} ref {ref['mH']:.4e};  m(HSO4) calc {r['m']['HSO4']:.4e} ref {ref['mHSO4']:.4e}")
        worst = 0
        for s, v in ref["g"].items():
            d = r["gamma"][s] / v - 1
            worst = max(worst, abs(d))
            print(f"  gamma {s:5s} calc {r['gamma'][s]:.5f} ref {v:.5f}  {100*d:+.3f}%")
        print(f"  worst activity-coefficient error: {100*worst:.3f}%")


if __name__ == "__main__":
    verify(True)
    verify(False)
