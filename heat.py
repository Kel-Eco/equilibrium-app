"""Heat of the reactions that follow an addition, from what actually reacted.

Every species gets an enthalpy relative to the fully protonated form of its acid system, H+ and H2O:
    h(form k) = sum of the ionization heats of steps 1..k,   h(OH-) = +55.8 kJ/mol,   h(H+) = 0.
The heat of the reactions is then  q = sum n h (after) - sum n h (before) - sum n h (as added).
Clusters and steps without a published heat count as zero and are reported."""
import re

AMM, CARB = "ammonium", "carbonic acid"
PAIRS = ("MgCO3", "CaCO3")
H_WATER = 55.8                 # H2O -> H+ + OH-, kJ per mol


class Side:
    """Amounts (mol) and charges of a solved solution. core: molality, charges, systems."""

    def __init__(self, core, w_kg, factor=1.0):
        self.w, self.z = w_kg, core["charges"]
        self.n = {i: v * w_kg * factor for i, v in core["molality"].items()}
        self.sys, self.h, self.unknown = {}, {"H+": 0.0, "OH-": H_WATER}, set()
        for s in core["systems"]:
            u = {i: (1, z) for i, z in zip(s["ids"], s["zs"])}
            x = 0.0
            for i, d in zip(s["ids"], [0.0] + list(s["dH"])):
                x += d
                self.h[i] = x
            if any(d == 0 for d in s["dH"]):
                self.unknown.add(s["name"])
            u.update({p["id"]: (p["n"], p["charge"]) for p in s.get("polymers") or []})
            if s["name"] == CARB:
                u.update({p: (1, -2) for p in PAIRS if p in self.n})
                self.h.update({p: self.h["CO3-2"] for p in PAIRS})
            self.sys[s["name"]] = u

    def charge(self, name):
        return sum(z * self.n.get(i, 0) for i, (k, z) in self.sys.get(name, {}).items())

    def heat(self, name):
        return sum(self.h.get(i, 0) * self.n.get(i, 0) for i in self.sys.get(name, {}))


def _as_added(units, n, z):
    """The forms a chemical is written as: n mol of the acid system with average charge z. {id: mol}"""
    for i, (k, q) in units.items():
        if k > 1 and abs(q / k - z) < 0.01:
            return {i: n / k}
    mono = sorted(((q, i) for i, (k, q) in units.items() if k == 1 and i not in PAIRS), reverse=True)
    for (q1, i1), (q0, i0) in zip(mono, mono[1:]):
        if q0 - 1e-9 <= z <= q1 + 1e-9:
            f = (z - q0) / (q1 - q0)
            return {k: v for k, v in ((i1, n * f), (i0, n * (1 - f))) if v > 1e-6 * n}
    return {mono[0][1] if z > mono[0][0] else mono[-1][1]: n}


def as_added(side, brought):
    """({system: {form: mol}}, {system: average charge}, free): the forms a chemical is written as, before it reacts.
    free > 0 is H+ from a strong acid, free < 0 is OH- from a strong base."""
    ions = sum(side.z[i] * n for i, n in brought["ions"].items())
    acids = {k: v for k, v in brought["acids"].items() if v > 0}
    left, z = -ions, {}
    if AMM in acids and len(acids) > 1:
        z[AMM] = 1.0
        left -= acids[AMM]
    rest = [k for k in acids if k not in z]
    total = sum(acids[k] for k in rest)
    for k in rest:
        qs = [q / m for m, q in side.sys[k].values()]
        z[k] = min(max(qs), max(min(qs), left / total))
    free = left - sum(z[k] * acids[k] for k in rest)
    free = 0.0 if abs(free) < 1e-9 * (abs(ions) + total + 1e-30) else free
    return {k: _as_added(side.sys[k], acids[k], z[k]) for k in acids}, z, free


def reactions(before, after, brought=None, reagent=None):
    """Heat of reaction (kJ, negative = released) and its parts: [(name, mol H+ taken up or water formed, kJ)].
    before, after, reagent: Side. brought: what a chemical adds, when it is not a solved solution."""
    if reagent is None:
        forms, z, free = as_added(after, brought)
        h_add = {k: sum(after.h.get(i, 0) * v for i, v in f.items()) for k, f in forms.items()}
        q_add = {k: z[k] * sum(after.sys[k][i][0] * v for i, v in forms[k].items()) for k in forms}
        oh_add = max(-free, 0.0)
    else:
        h_add = {k: reagent.heat(k) for k in reagent.sys}
        q_add = {k: reagent.charge(k) for k in reagent.sys}
        oh_add = reagent.n.get("OH-", 0.0)
    parts, unknown = [], []
    water = before.n.get("OH-", 0.0) + oh_add - after.n.get("OH-", 0.0)      # OH- used up = water formed
    parts.append(("water", water, -H_WATER * water))
    for k in after.sys:
        took = after.charge(k) - before.charge(k) - q_add.get(k, 0.0)
        parts.append((k, took, after.heat(k) - before.heat(k) - h_add.get(k, 0.0)))
        if k in after.unknown and abs(took) > 1e-4 * after.w:
            unknown.append(k)
    return sum(p[2] for p in parts), parts, unknown
