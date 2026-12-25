"""Activity-coefficient models: Davies, SIT (specific ion interaction theory) and Pitzer. Molality basis.

Each function takes m {species: mol/kg water}, z {species: charge} and T in C, and returns a dict with
  lng  {species: natural log of the activity coefficient},  I,  aw (water activity),  phi (Pitzer only).
coverage() says how much of a mixture a model has published constants for; the solver uses it to choose.
"""
import math

import ion_interactions as D
from pitzer import A_phi

LN10 = math.log(10)
M_W = 0.01801528
B_PITZER = 1.2
SIT_B = 1.5


def debye_A(T):
    """log10 Debye-Hueckel slope from the osmotic slope, so all models share one value: A = 3 A_phi / ln 10."""
    return 3 * A_phi(T + 273.15) / LN10


def ionic_strength(m, z):
    return 0.5 * sum(v * z[i] ** 2 for i, v in m.items())


def _split(m, z):
    c = [i for i, v in m.items() if z[i] > 0 and v > 0]
    a = [i for i, v in m.items() if z[i] < 0 and v > 0]
    n = [i for i, v in m.items() if z[i] == 0 and v > 0]
    return c, a, n


# ---------------------------------------------------------------- Davies
def davies(m, z, T, extra=None):
    I = ionic_strength(m, z)
    A, s = debye_A(T), math.sqrt(I)
    f = -A * LN10 * (s / (1 + s) - 0.3 * I)
    return {"lng": {i: f * z[i] ** 2 for i in m}, "I": I, "aw": 1.0}


# ---------------------------------------------------------------- SIT
def sit_eps(c, a):
    """(epsilon, source, kind) with kind 'published', 'similar' (borrowed from a similar ion) or 'none' (taken as 0)."""
    r = D.SIT_EPS.get(f"{c}|{a}")
    if r:
        return r[0], r[1], "published"
    like = lambda i: D.SIT_LIKE.get(i, i)
    c1, a1 = like(c), like(a)
    for cc, aa in ((c, a1), (c1, a), (c1, a1), (like(c1), a1)):
        r = D.SIT_EPS.get(f"{cc}|{aa}")
        if r:
            return r[0], r[1], "similar"
    return 0.0, None, "none"


def sit(m, z, T, extra=None):
    I = ionic_strength(m, z)
    A, s = debye_A(T), math.sqrt(I)
    dh = -A * LN10 * s / (1 + SIT_B * s)
    cat, an, _ = _split(m, z)
    lng = {i: dh * z[i] ** 2 for i in m}
    for c in cat:
        for a in an:
            e = sit_eps(c, a)[0] * LN10
            lng[c] += e * m[a]
            lng[a] += e * m[c]
    return {"lng": lng, "I": I, "aw": math.exp(-M_W * sum(m.values()))}


# ---------------------------------------------------------------- Pitzer
def _g(x):
    return 2 * (1 - (1 + x) * math.exp(-x)) / x ** 2 if x > 1e-6 else 1.0


def _gp(x):
    return -2 * (1 - (1 + x + x * x / 2) * math.exp(-x)) / x ** 2 if x > 1e-6 else 0.0


def _J(x):
    """Pitzer (1975) eq. 47, a fit to the unsymmetrical-mixing integral J(x)."""
    return x / (4 + 4.581 * x ** -0.7237 * math.exp(-0.0120 * x ** 0.528))


def _dJ(x):
    h = 1e-4 * x
    return (_J(x + h) - _J(x - h)) / (2 * h)


def e_theta(zi, zj, I, Ap):
    if zi == zj or I <= 0:
        return 0.0, 0.0
    s = math.sqrt(I)
    xij, xii, xjj = 6 * zi * zj * Ap * s, 6 * zi * zi * Ap * s, 6 * zj * zj * Ap * s
    Et = zi * zj / (4 * I) * (_J(xij) - _J(xii) / 2 - _J(xjj) / 2)
    Ep = -Et / I + zi * zj / (8 * I * I) * (xij * _dJ(xij) - xii * _dJ(xii) / 2 - xjj * _dJ(xjj) / 2)
    return Et, Ep


def ca_params(c, a, extra=None):
    """(beta0, beta1, beta2, Cphi, source) or None. extra: a visitor's own values (locker) take priority."""
    k = f"{c}|{a}"
    return (extra or {}).get(k) or D.PITZER_CA.get(k)


def pitzer(m, z, T, extra=None):
    I = ionic_strength(m, z)
    cat, an, neu = _split(m, z)
    lng = {i: 0.0 for i in m}
    if not cat or not an or I <= 0:
        return {"lng": lng, "I": I, "aw": 1.0, "phi": 1.0, "F": 0.0}
    s, Ap = math.sqrt(I), A_phi(T + 273.15)
    Z = sum(m[i] * abs(z[i]) for i in cat + an)
    B, Bp, Bf, C = {}, {}, {}, {}
    for c in cat:
        for a in an:
            p = ca_params(c, a, extra)
            b0, b1, b2, cf = p[:4] if p else (0.0, 0.0, 0.0, 0.0)
            a1 = 1.4 if (z[c] == 2 and z[a] == -2) else 2.0
            x1, x2 = a1 * s, 12.0 * s
            B[c, a] = b0 + b1 * _g(x1) + b2 * _g(x2)
            Bp[c, a] = (b1 * _gp(x1) + b2 * _gp(x2)) / I
            Bf[c, a] = b0 + b1 * math.exp(-x1) + b2 * math.exp(-x2)
            C[c, a] = cf / (2 * math.sqrt(abs(z[c] * z[a])))
    et = {}

    def Phi(i, j):
        k = "|".join(sorted((i, j)))
        zk = (abs(z[i]), abs(z[j])) if abs(z[i]) <= abs(z[j]) else (abs(z[j]), abs(z[i]))
        if zk not in et:
            et[zk] = e_theta(zk[0], zk[1], I, Ap)
        t = D.PITZER_THETA.get(k, (0.0,))[0]
        return t + et[zk][0], et[zk][1]
    psi = lambda i, j, k: D.PITZER_PSI.get("|".join(sorted((i, j, k))), (0.0,))[0]
    pc = [(cat[i], cat[j]) for i in range(len(cat)) for j in range(i + 1, len(cat))]
    pa = [(an[i], an[j]) for i in range(len(an)) for j in range(i + 1, len(an))]
    F = -Ap * (s / (1 + B_PITZER * s) + (2 / B_PITZER) * math.log(1 + B_PITZER * s))
    F += sum(m[c] * m[a] * Bp[c, a] for c in cat for a in an)
    F += sum(m[i] * m[j] * Phi(i, j)[1] for i, j in pc + pa)
    cC = sum(m[c] * m[a] * C[c, a] for c in cat for a in an)
    for own, other, cross, get in ((cat, an, pa, lambda i, j: (i, j)), (an, cat, pc, lambda i, j: (j, i))):
        for i in own:
            t = z[i] ** 2 * F + sum(m[j] * (2 * B[get(i, j)] + Z * C[get(i, j)]) for j in other) + abs(z[i]) * cC
            for k in own:
                if k != i:
                    t += m[k] * (2 * Phi(i, k)[0] + sum(m[j] * psi(i, k, j) for j in other))
            t += sum(m[j] * m[k] * psi(i, j, k) for j, k in cross)
            lng[i] = t
    osm = -Ap * I * s / (1 + B_PITZER * s) + sum(m[c] * m[a] * (Bf[c, a] + Z * C[c, a]) for c in cat for a in an)
    for prs, other in ((pc, an), (pa, cat)):
        for i, j in prs:
            p, pp = Phi(i, j)
            osm += m[i] * m[j] * (p + I * pp + sum(m[k] * psi(i, j, k) for k in other))
    for n in neu:
        for i in cat + an:
            l = D.PITZER_LAMBDA.get(f"{n}|{i}", (0.0,))[0]
            if l:
                lng[n] += 2 * m[i] * l
                lng[i] += 2 * m[n] * l
                osm += m[n] * m[i] * l
    tot = sum(m.values())
    phi = 1 + 2 * osm / tot
    return {"lng": lng, "I": I, "aw": math.exp(-phi * M_W * tot), "phi": phi, "F": F}


MODELS = {"Davies": davies, "SIT": sit, "Pitzer": pitzer}


# ---------------------------------------------------------------- what is covered
def pairs(m, z, conj=frozenset(), floor=1e-6):
    """[(cation, anion, share)]: each cation-anion pair's share of all interactions, weighted by m_c m_a |z_c z_a|.
    H+ with OH- or with the ions of a weak acid in the beaker (conj) is left out: that interaction is the acid equilibrium itself."""
    c, a, _ = _split(m, z)
    w = {(i, j): m[i] * m[j] * abs(z[i] * z[j]) for i in c for j in a if not (i == "H+" and (j == "OH-" or j in conj)) and j != "OH-" or (j == "OH-" and i != "H+")}
    t = sum(w.values())
    return sorted(((i, j, v / t) for (i, j), v in w.items() if v / t > floor), key=lambda r: -r[2]) if t > 0 else []


def coverage(model, m, z, conj=frozenset(), extra=None):
    """(share of interactions with published constants, [(cation, anion, share) without])."""
    ps = pairs(m, z, conj)
    if model == "Pitzer":
        miss = [p for p in ps if not ca_params(p[0], p[1], extra)]
    elif model == "SIT":
        miss = [p for p in ps if sit_eps(p[0], p[1])[2] != "published"]
    else:
        return 1.0, []
    return 1 - sum(p[2] for p in miss), miss


def interactions(model, m, z, conj=frozenset(), extra=None, floor=1e-3):
    """The constants that matter for this mixture, largest interactions first:
    {'pairs': [(c, a, values..., source, kind)], 'theta': [(i, j, value, source)], 'psi': [...], 'lambda': [...]}"""
    out = {"pairs": [], "theta": [], "psi": [], "lambda": [], "etheta": False}
    if model == "Davies":
        return out
    ps = pairs(m, z, conj, floor)
    if model == "SIT":
        out["pairs"] = [(c, a, *sit_eps(c, a)) for c, a, _ in ps]
        return out
    for c, a, _ in ps:
        p = ca_params(c, a, extra)
        out["pairs"].append((c, a, p[:4] if p else None, p[4] if p else None, "published" if p else "none"))
    tot = sum(m.values())
    c, a, n = _split(m, z)
    c, a, n = ([i for i in g if m[i] > 1e-3 * tot] for g in (c, a, n))
    for g, o in ((c, a), (a, c)):
        for x in range(len(g)):
            for y in range(x + 1, len(g)):
                i, j = g[x], g[y]
                out["etheta"] |= abs(z[i]) != abs(z[j])
                t = D.PITZER_THETA.get("|".join(sorted((i, j))))
                if t:
                    out["theta"].append((i, j, t[0], t[1]))
                for k in o:
                    t = D.PITZER_PSI.get("|".join(sorted((i, j, k))))
                    if t:
                        out["psi"].append((i, j, k, t[0], t[1]))
    for i in n:
        for k in c + a:
            t = D.PITZER_LAMBDA.get(f"{i}|{k}")
            if t:
                out["lambda"].append((i, k, t[0], t[1]))
    return out
