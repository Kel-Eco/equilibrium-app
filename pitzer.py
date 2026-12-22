"""Pitzer ion-interaction model (molality basis) for the high-ionic-strength solver.

Parameters are read from the locker. Missing parameters are treated as zero and reported,
never silently hidden. Neutral-species terms (lambda, zeta) and the unsymmetrical
mixing terms (E-theta) are not implemented yet.
"""
import math
from scipy.optimize import brentq

from locker import Locker, _key

M_W = 0.01801528  # kg/mol water
B_PITZER = 1.2


def A_phi(T_K):
    """Debye-Hueckel osmotic coefficient slope (kg^0.5 mol^-0.5).
    Quadratic fit through 0, 25 and 50 C values; approximate, valid 0-50 C only."""
    t = T_K - 298.15
    return 0.3915 + 6.7e-4 * t + 3.12e-6 * t * t


def pKw(T_K):
    return 4470.99 / T_K - 6.0875 + 0.01706 * T_K


def pK_vant_hoff(pK25, dH_kJ, T_K, R=8.314462618):
    lnK = -pK25 * math.log(10) - (dH_kJ * 1000 / R) * (1 / T_K - 1 / 298.15)
    return -lnK / math.log(10)


def _g(x):
    return 2 * (1 - (1 + x) * math.exp(-x)) / x**2 if x > 1e-8 else 1.0


def _gp(x):
    return -2 * (1 - (1 + x + x * x / 2) * math.exp(-x)) / x**2 if x > 1e-8 else 0.0


# Zero by convention, not missing: the interacting species are linked by an equilibrium, so the
# parameter would be redundant (Humphreys et al. 2022, Appendix A, categories ii and iii).
REDUNDANT_ZERO = {
    ("theta", "HSO4-", "SO4-2"),
    ("theta", "HSO4-", "OH-"),
    ("psi", "H+", "HSO4-", "SO4-2"),
    ("psi", "H+", "Na+", "SO4-2"),
    ("binary", "H+", "OH-"),
}
_REDUNDANT = {(k[0],) + tuple(sorted(k[1:])) for k in REDUNDANT_ZERO}


class PitzerModel:
    def __init__(self, locker, T_K=298.15):
        self.L, self.T = locker, T_K
        self.missing = set()
        self.warnings = []

    def _note_missing(self, key):
        if (key[0],) + tuple(sorted(key[1:])) not in _REDUNDANT:
            self.missing.add(key)

    # ---- parameter access (with temperature dependence p = p_ref + dp/dT * (T - T_ref))
    def _p(self, rec, name):
        return rec[name] + rec.get("dT", {}).get(name, 0.0) * (self.T - rec["T_ref"])

    def _binary(self, c, a):
        rec = self.L.binary(c, a)
        if rec is None:
            self._note_missing(("binary", c, a))
            return 0.0, 0.0, 0.0, 0.0
        return tuple(self._p(rec, n) for n in ("beta0", "beta1", "beta2", "Cphi"))

    def _theta(self, i, j):
        if i == j:
            return 0.0
        rec = self.L.data["theta"].get(_key(i, j))
        if rec is None:
            self._note_missing(("theta",) + tuple(sorted((i, j))))
            return 0.0
        return rec["theta"]

    def _psi(self, i, j, k):
        rec = self.L.data["psi"].get(_key(i, j, k))
        if rec is None:
            self._note_missing(("psi",) + tuple(sorted((i, j, k))))
            return 0.0
        return rec["psi"]

    # ---- core calculation
    def compute(self, m):
        """m: {species_id: molality}. Returns dict with ln_gamma, phi, I, a_w, F, and term values."""
        z = {s: self.L._charge(s) for s in m}
        cats = [s for s in m if z[s] > 0 and m[s] > 0]
        ans = [s for s in m if z[s] < 0 and m[s] > 0]
        I = 0.5 * sum(m[s] * z[s] ** 2 for s in cats + ans)
        Z = sum(m[s] * abs(z[s]) for s in cats + ans)
        sI = math.sqrt(I)
        Ap = A_phi(self.T)
        B, Bp, Bphi, C = {}, {}, {}, {}
        for c in cats:
            for a in ans:
                b0, b1, b2, cphi = self._binary(c, a)
                a1 = 1.4 if abs(z[c] * z[a]) == 4 else 2.0
                a2 = 12.0
                B[c, a] = b0 + b1 * _g(a1 * sI) + b2 * _g(a2 * sI)
                Bp[c, a] = (b1 * _gp(a1 * sI) + b2 * _gp(a2 * sI)) / I
                Bphi[c, a] = b0 + b1 * math.exp(-a1 * sI) + b2 * math.exp(-a2 * sI)
                C[c, a] = cphi / (2 * math.sqrt(abs(z[c] * z[a])))
        f_dh = sI / (1 + B_PITZER * sI) + (2 / B_PITZER) * math.log(1 + B_PITZER * sI)
        F = -Ap * f_dh + sum(m[c] * m[a] * Bp[c, a] for c in cats for a in ans)
        cacaC = sum(m[c] * m[a] * C[c, a] for c in cats for a in ans)

        lng = {}
        for M in cats:
            s = z[M] ** 2 * F
            s += sum(m[a] * (2 * B[M, a] + Z * C[M, a]) for a in ans)
            for c in cats:
                if c != M:
                    s += m[c] * (2 * self._theta(M, c) + sum(m[a] * self._psi(M, c, a) for a in ans))
            for i, a in enumerate(ans):
                for a2 in ans[i + 1:]:
                    s += m[a] * m[a2] * self._psi(M, a, a2)
            lng[M] = s + abs(z[M]) * cacaC
        for X in ans:
            s = z[X] ** 2 * F
            s += sum(m[c] * (2 * B[c, X] + Z * C[c, X]) for c in cats)
            for a in ans:
                if a != X:
                    s += m[a] * (2 * self._theta(X, a) + sum(m[c] * self._psi(X, a, c) for c in cats))
            for i, c in enumerate(cats):
                for c2 in cats[i + 1:]:
                    s += m[c] * m[c2] * self._psi(c, c2, X)
            lng[X] = s + abs(z[X]) * cacaC

        osm = -Ap * I**1.5 / (1 + B_PITZER * sI)
        osm += sum(m[c] * m[a] * (Bphi[c, a] + Z * C[c, a]) for c in cats for a in ans)
        for i, c in enumerate(cats):
            for c2 in cats[i + 1:]:
                osm += m[c] * m[c2] * (self._theta(c, c2) + sum(m[a] * self._psi(c, c2, a) for a in ans))
        for i, a in enumerate(ans):
            for a2 in ans[i + 1:]:
                osm += m[a] * m[a2] * (self._theta(a, a2) + sum(m[c] * self._psi(a, a2, c) for c in cats))
        phi = 1 + 2 * osm / sum(m[s] for s in cats + ans)
        ln_aw = -phi * M_W * sum(m[s] for s in cats + ans)
        return {"ln_gamma": lng, "phi": phi, "I": I, "a_w": math.exp(ln_aw), "F": F, "A_phi": Ap}

    def mean_gamma(self, m, cation, anion):
        r = self.compute(m)["ln_gamma"]
        zc, za = self.L._charge(cation), abs(self.L._charge(anion))
        nu_c, nu_a = za, zc
        return math.exp((nu_c * r[cation] + nu_a * r[anion]) / (nu_c + nu_a))


# ---------------------------------------------------------------- speciation solver
def solve_sulfate_system(inputs, temp_C=25.0, locker=None):
    """inputs: molalities (mol/kg water) of any of H2SO4, Na2SO4, NaHSO4, NaCl, HCl, NaOH.
    Species: H+, OH-, Na+, Cl-, HSO4-, SO4-2. Returns a dict of results plus an equation trace."""
    L = locker or Locker("locker.json")
    T = temp_C + 273.15
    inp = {k: float(inputs.get(k, 0.0)) for k in ("H2SO4", "Na2SO4", "NaHSO4", "NaCl", "HCl", "NaOH")}
    m_S = inp["H2SO4"] + inp["Na2SO4"] + inp["NaHSO4"]
    m_Na = 2 * inp["Na2SO4"] + inp["NaHSO4"] + inp["NaCl"] + inp["NaOH"]
    m_Cl = inp["NaCl"] + inp["HCl"]
    if m_S + m_Na + m_Cl <= 0:
        raise ValueError("Enter at least one solute.")

    step = L.data["acids"]["sulfuric acid (2nd step)"]["steps"][0]
    K = 10 ** -pK_vant_hoff(step["pKa25"], step["dH_kJ"], T)
    Kw = 10 ** -pKw(T)
    model = PitzerModel(L, T)

    lng = {s: 0.0 for s in ("H+", "OH-", "Na+", "Cl-", "HSO4-", "SO4-2")}
    a_w = 1.0
    for _ in range(500):
        gH, gOH, gHS, gS = (math.exp(lng[s]) for s in ("H+", "OH-", "HSO4-", "SO4-2"))

        def species(mH):
            R = K * gHS / (mH * gH * gS)  # m_SO4 / m_HSO4 from the mass-action law
            return {"H+": mH, "OH-": Kw * a_w / (mH * gH * gOH), "Na+": m_Na, "Cl-": m_Cl,
                    "HSO4-": m_S / (1 + R), "SO4-2": m_S * R / (1 + R)}

        def charge(mH):
            sp = species(mH)
            return sp["H+"] + sp["Na+"] - sp["OH-"] - sp["Cl-"] - sp["HSO4-"] - 2 * sp["SO4-2"]

        mH = brentq(charge, 1e-14, 100.0, xtol=1e-15, rtol=1e-13)
        sp = species(mH)
        res = model.compute({s: c for s, c in sp.items() if c > 1e-9})
        new = {s: res["ln_gamma"].get(s, lng[s]) for s in lng}
        delta = max(abs(new[s] - lng[s]) for s in lng)
        lng = {s: 0.5 * lng[s] + 0.5 * new[s] for s in lng}  # damped fixed-point update
        a_w = res["a_w"]
        if delta < 1e-10:
            break

    gam = {s: math.exp(v) for s, v in lng.items()}
    pH_free = -math.log10(sp["H+"] * gam["H+"])
    total_acid = sp["H+"] + sp["HSO4-"]
    trace = [
        ("Ionic strength", "I = 1/2 sum(m_i z_i^2)", f"I = {res['I']:.5g} mol/kg"),
        ("Debye-Hueckel term", "F = -A_phi [ sqrt(I)/(1+b sqrt(I)) + (2/b) ln(1+b sqrt(I)) ] + sum m_c m_a B'_ca",
         f"A_phi = {res['A_phi']:.4f}, b = 1.2, F = {res['F']:.5f}"),
        ("Pitzer cation", "ln g_M = z_M^2 F + sum_a m_a (2 B_Ma + Z C_Ma) + sum_c m_c (2 Phi_Mc + sum_a m_a psi_Mca)"
                          " + sum_{a<a'} m_a m_a' psi_Maa' + |z_M| sum_c sum_a m_c m_a C_ca",
         ", ".join(f"g({s}) = {gam[s]:.4f}" for s in ("H+", "Na+") if sp[s] > 0)),
        ("Pitzer anion", "ln g_X = z_X^2 F + sum_c m_c (2 B_cX + Z C_cX) + sum_a m_a (2 Phi_Xa + sum_c m_c psi_Xac)"
                         " + sum_{c<c'} m_c m_c' psi_cc'X + |z_X| sum_c sum_a m_c m_a C_ca",
         ", ".join(f"g({s}) = {gam[s]:.4f}" for s in ("Cl-", "HSO4-", "SO4-2", "OH-") if sp[s] > 0)),
        ("Binary terms", "B = b0 + b1 g(a1 sqrt(I)) + b2 g(a2 sqrt(I));  g(x) = 2[1-(1+x)e^-x]/x^2;  C = Cphi/(2 sqrt|zM zX|)",
         "parameters from the locker"),
        ("Osmotic coefficient", "phi - 1 = (2/sum m)[ -A_phi I^1.5/(1+b sqrt(I)) + sum m_c m_a (B^phi + Z C) + ... ]",
         f"phi = {res['phi']:.4f}"),
        ("Water activity", "ln a_w = -phi M_w sum(m_i)", f"a_w = {a_w:.5f}"),
        ("HSO4- dissociation", "K = a_H a_SO4 / a_HSO4 = (m_H g_H)(m_SO4 g_SO4) / (m_HSO4 g_HSO4)",
         f"K(T) = {K:.5g} (van 't Hoff from pK25 = {step['pKa25']}, dH = {step['dH_kJ']} kJ/mol)"),
        ("Water autoionization", "Kw = a_H a_OH / a_w", f"Kw = {Kw:.4g}"),
        ("Sulfur mass balance", "m_S = m_HSO4 + m_SO4", f"m_S = {m_S:g} mol/kg"),
        ("Charge balance", "m_H + m_Na - m_OH - m_Cl - m_HSO4 - 2 m_SO4 = 0", "solved for m_H (Brent), activities iterated"),
        ("pH (free scale)", "pH_F = -log10(m_H)  [activity-based: -log10(m_H g_H)]", f"pH(activity) = {pH_free:.4f}"),
        ("pH (total scale)", "pH_T = -log10(m_H + m_HSO4)", f"pH_T = {-math.log10(total_acid):.4f}"),
    ]
    warnings = []
    if res["I"] > 6.0:
        warnings.append(f"I = {res['I']:.2f} mol/kg exceeds the 6 mol/kg range these parameters were fit to.")
    if not 273.15 <= T <= 323.15:
        warnings.append("Temperature outside 0-50 C: A_phi fit and parameters are not validated.")
    psi_missing = [ids for kind, *ids in sorted(model.missing) if kind == "psi"]
    for kind, *ids in sorted(model.missing):
        if kind != "psi":
            warnings.append(f"Missing {kind} parameter for {', '.join(ids)}; treated as 0.")
    if psi_missing:
        warnings.append(f"{len(psi_missing)} ternary (psi) mixing terms are missing and treated as 0, "
                        f"e.g. {', '.join(psi_missing[0])}.")
    used = [k for k in L.data["binary"] if all(i in sp and sp[i] > 1e-9 for i in k.split("|"))]
    if any(not L.data["binary"][k]["verified"] for k in used):
        warnings.append("Some parameters used are marked unverified in the locker.")
    return {"molality": sp, "gamma": gam, "I": res["I"], "pH_free": pH_free,
            "pH_total": -math.log10(total_acid * 1.0) if total_acid > 0 else None,
            "a_w": a_w, "phi": res["phi"], "K_HSO4": K, "trace": trace, "warnings": warnings,
            "a_H": sp["H+"] * gam["H+"], "a_SO4": sp["SO4-2"] * gam["SO4-2"]}


if __name__ == "__main__":
    import os
    import tempfile

    L = Locker(os.path.join(tempfile.mkdtemp(), "locker.json"))
    print("== Machinery check: mean activity coefficients vs. tabulated experimental values")
    checks = [("NaCl", "Na+", "Cl-", {"Na+": 1, "Cl-": 1}, [(0.1, 0.778), (1.0, 0.657), (3.0, 0.714), (6.0, 0.986)]),
              ("HCl", "H+", "Cl-", {"H+": 1, "Cl-": 1}, [(0.1, 0.796), (1.0, 0.809), (6.0, 3.22)]),
              ("Na2SO4", "Na+", "SO4-2", {"Na+": 2, "SO4-2": 1}, [(0.1, 0.445), (0.5, 0.266), (1.0, 0.204)])]
    pm = PitzerModel(L, 298.15)
    for name, c, a, stoich, pts in checks:
        for mol, ref in pts:
            calc = pm.mean_gamma({s: n * mol for s, n in stoich.items()}, c, a)
            print(f"{name:7s} {mol:4.1f} m  calc {calc:6.3f}   ref {ref:6.3f}   diff {100*(calc-ref)/ref:+5.1f}%")
    print("\n== H2SO4 (1st dissociation complete, HSO4- <-> H+ + SO4-2 explicit)")
    for mol in (0.01, 0.1, 0.5, 1.0, 3.0):
        r = solve_sulfate_system({"H2SO4": mol}, 25.0, L)
        stoich_g = (r["a_H"] ** 2 * r["a_SO4"] / (4 * mol**3)) ** (1 / 3)
        print(f"{mol:5.2f} m: pH={r['pH_free']:.3f}  I={r['I']:.3f}  g+-(stoich)={stoich_g:.3f}  "
              f"HSO4-={r['molality']['HSO4-']:.4f}  SO4={r['molality']['SO4-2']:.4f}")
    print("known g+- for H2SO4: 0.01m ~0.54, 0.1m ~0.27, 0.5m ~0.15, 1m ~0.13, 3m ~0.14")
    print("\nWarnings for 0.1 m H2SO4 + 0.5 m NaCl:")
    r = solve_sulfate_system({"H2SO4": 0.1, "NaCl": 0.5}, 25.0, L)
    print(f"pH={r['pH_free']:.3f}, I={r['I']:.3f}")
    for w in r["warnings"]:
        print(" -", w)
