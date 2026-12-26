"""Things you can add to the beaker, and the ions they release.

A compound is described by what it contributes to the solution:
  acids : {acid-system name in the locker: moles per mole of compound}   (weak/polyprotic systems)
  ions  : {ion id: moles per mole of compound}                           (fully dissociated ions)
H+ and OH- are never listed; electroneutrality supplies them. So HCl is just Cl-, NaOH is just Na+,
NaH2PO4 is phosphoric acid + Na+, and Na2CO3 is carbonic acid + 2 Na+.

assay  : fraction of the product mass that is the named formula (the rest is water), e.g. 0.37 for
         concentrated HCl. A hydrate formula such as 'MgCl2.6H2O' releases its crystal water.

Every record carries a source and a verified flag. The values below are common textbook figures
entered from memory and are all marked unverified (densities of concentrated reagents and heats of solution too; heats are rough, 'as supplied' into water, kJ/mol): check them against the CRC Handbook or NIST
before research use.
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMA_VERSION = 1

ATOMIC = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "Na": 22.990, "Mg": 24.305,
          "P": 30.974, "S": 32.06, "Cl": 35.45, "K": 39.098, "Ca": 40.078, "Sr": 87.62,
          "Mo": 95.95, "Sb": 121.76, "Li": 6.94, "B": 10.81, "F": 18.998, "Br": 79.904, "I": 126.904}
WATER_M = 2 * ATOMIC["H"] + ATOMIC["O"]


def _atomic_replace(tmp, path, tries=8):
    """os.replace with retries. On Windows, OneDrive/antivirus can briefly lock the target (WinError 5/32);
    after the retries, fall back to writing the contents straight into the target file."""
    import time
    for k in range(tries):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            time.sleep(0.15 * (k + 1))
    with open(tmp, "rb") as f:
        data = f.read()
    with open(path, "wb") as f:       # last resort: not atomic, but does not need to replace the locked name
        f.write(data)
    try:
        os.remove(tmp)
    except OSError:
        pass


class CompoundError(ValueError):
    pass


# --------------------------------------------------------------------- formulas
def _parse(s):
    tokens = re.findall(r"[A-Z][a-z]?|\(|\)|\d+", s)
    stack, i = [{}], 0
    while i < len(tokens):
        t = tokens[i]
        if t == "(":
            stack.append({})
        elif t == ")":
            grp, n = stack.pop(), 1
            if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                n = int(tokens[i + 1]); i += 1
            for k, v in grp.items():
                stack[-1][k] = stack[-1].get(k, 0) + v * n
        elif t.isdigit():
            pass
        else:
            n = 1
            if i + 1 < len(tokens) and tokens[i + 1].isdigit():
                n = int(tokens[i + 1]); i += 1
            if t not in ATOMIC:
                raise CompoundError(f"Unknown element '{t}' in formula '{s}'")
            stack[-1][t] = stack[-1].get(t, 0) + n
        i += 1
    return stack[0]


def _mass(counts):
    return sum(ATOMIC[e] * n for e, n in counts.items())


def formula_parts(formula):
    """[(part, multiplier)]: 'CaCl2·2H2O' -> [('CaCl2', 1), ('H2O', 2)]. The separator may be ·, * or a full stop; '·0.5H2O' means half."""
    f = re.sub(r"([·*]\d+|\.0)\.(\d)", r"\1,\2", formula.replace(" ", ""))       # protect the decimal point of a multiplier
    parts = re.split(r"[·.*]", f)
    out = [(parts[0], 1)]
    for p in parts[1:]:
        m = re.match(r"^(\d+(?:,\d+)?)?(.*)$", p)
        k = float(m.group(1).replace(",", ".")) if m.group(1) else 1
        out.append((m.group(2), int(k) if k == int(k) else k))
    return out


def formula_counts(formula):
    """Atoms of each element in the whole formula."""
    c = {}
    for part, k in formula_parts(formula):
        for e, n in _parse(part).items():
            c[e] = c.get(e, 0) + k * n
    return c


def formula_masses(formula):
    """Returns (molar mass of the formula as written, anhydrous molar mass, moles of crystal water)."""
    parts = formula_parts(formula)
    total = sum(k * _mass(_parse(p)) for p, k in parts)
    n_water = sum(k for p, k in parts[1:] if p == "H2O")
    return total, total - n_water * WATER_M, n_water


def species_mass(ion_id):
    """Molar mass (g/mol) of an ion or neutral species id such as 'Na+', 'SO4-2', 'H3Cit'."""
    if ion_id == "H2BO3-":
        ion_id = "BO4H4-"                 # the tetrahydroxy ion, B(OH)4-: H2BO3- plus one water
    if ion_id == "H2CO3":
        ion_id = "CO2"                    # this id stands for CO2*, nearly all of it CO2(aq); see co2_star.py
    f = re.sub(r"[+-]\d*$", "", ion_id)
    for a, b in (("TrisH", "C4H12NO3"), ("Tris", "C4H11NO3"), ("Cit", "C6H5O7"), ("Ox", "C2O4"),
                 ("Tart", "C4H4O6"), ("Asc", "C6H6O6"), ("Phth", "C8H4O4")):
        f = f.replace(a, b)
    return _mass(_parse(f))


# --------------------------------------------------------------------- ions
def _ion(z, lam, src="CRC-type literature value, entered from memory"):
    return {"charge": z, "lambda0": lam, "source": src, "verified": False}


# lambda0: limiting molar ionic conductivity at 25 C, S cm2 / mol (per mole of ion, not per equivalent)
ION_SEED = {
    "H+": _ion(1, 349.8), "OH-": _ion(-1, 198.0),
    "Na+": _ion(1, 50.1), "K+": _ion(1, 73.5), "Mg+2": _ion(2, 106.1), "Ca+2": _ion(2, 119.0),
    "Cl-": _ion(-1, 76.3), "NO3-": _ion(-1, 71.5),
    "NH4+": _ion(1, 73.5), "NH3": _ion(0, 0.0),
    "HSO4-": _ion(-1, 52.0), "SO4-2": _ion(-2, 160.0),
    "CH3COOH": _ion(0, 0.0), "CH3COO-": _ion(-1, 40.9),
    "HCOOH": _ion(0, 0.0), "HCOO-": _ion(-1, 54.6),
    "H2CO3": _ion(0, 0.0), "HCO3-": _ion(-1, 44.5), "CO3-2": _ion(-2, 138.6),
    "H3PO4": _ion(0, 0.0), "H2PO4-": _ion(-1, 36.0),
    "HPO4-2": _ion(-2, 114.0, "approximate literature value, entered from memory"),
    "PO4-3": _ion(-3, 207.0, "approximate literature value, entered from memory"),
    "H3Cit": _ion(0, 0.0), "H2Cit-": _ion(-1, 30.0, "rough estimate"),
    "HCit-2": _ion(-2, 80.0, "rough estimate"), "Cit-3": _ion(-3, 210.0, "rough estimate"),
}


# --------------------------------------------------------------------- compounds
def _c(formula, kind, acids=None, ions=None, assay=1.0, note="", density=None, dH=None, acid_eq=0.0, base_eq=0.0):
    return {"formula": formula, "kind": kind, "acids": acids or {}, "ions": ions or {}, "assay": assay,
            "density": density, "dH_soln_kJ": dH, "acid_eq": acid_eq, "base_eq": base_eq, "note": note, "source": "textbook composition; molar mass computed from standard atomic weights",
            "verified": False}


SULF = "sulfuric acid (2nd step)"
COMPOUND_SEED = {
    "hydrochloric acid (37 wt%)": _c("HCl", "acid", ions={"Cl-": 1}, assay=0.37, note="concentrated reagent grade", density=1.19, dH=-15, acid_eq=1, base_eq=0),
    "nitric acid (69 wt%)": _c("HNO3", "acid", ions={"NO3-": 1}, assay=0.69, note="concentrated reagent grade", density=1.41, dH=-12, acid_eq=1, base_eq=0),
    "sulfuric acid (98 wt%)": _c("H2SO4", "acid", acids={SULF: 1}, assay=0.98, note="concentrated; first proton fully dissociated", density=1.84, dH=-85, acid_eq=2, base_eq=0),
    "phosphoric acid (85 wt%)": _c("H3PO4", "acid", acids={"phosphoric acid": 1}, assay=0.85, density=1.685, dH=-9, acid_eq=2, base_eq=0),
    "acetic acid (glacial)": _c("CH3COOH", "acid", acids={"acetic acid": 1}, density=1.049, dH=-1.5, acid_eq=1, base_eq=0),
    "formic acid": _c("HCOOH", "acid", acids={"formic acid": 1}, density=1.22, dH=-0.9, acid_eq=1, base_eq=0),
    "citric acid (anhydrous)": _c("C6H8O7", "acid", acids={"citric acid": 1}, dH=16, acid_eq=3, base_eq=0),
    "sodium hydroxide": _c("NaOH", "base", ions={"Na+": 1}, dH=-44.5, acid_eq=0, base_eq=1),
    "potassium hydroxide": _c("KOH", "base", ions={"K+": 1}, dH=-57.6, acid_eq=0, base_eq=1),
    "ammonia solution (28 wt% as NH3)": _c("NH3", "base", acids={"ammonium": 1}, assay=0.28,
                                           note="volatile; loss to the air is not modelled", density=0.9, dH=-4, acid_eq=0, base_eq=1),
    "sodium chloride": _c("NaCl", "salt", ions={"Na+": 1, "Cl-": 1}, dH=3.9, acid_eq=0, base_eq=0),
    "potassium chloride": _c("KCl", "salt", ions={"K+": 1, "Cl-": 1}, dH=17.2, acid_eq=0, base_eq=0),
    "sodium sulfate": _c("Na2SO4", "salt", acids={SULF: 1}, ions={"Na+": 2}, dH=-2.3, acid_eq=0, base_eq=0),
    "magnesium sulfate (anhydrous)": _c("MgSO4", "salt", acids={SULF: 1}, ions={"Mg+2": 1},
                                        note="MgSO4 ion pairing is not modelled", dH=-91, acid_eq=0, base_eq=0),
    "magnesium chloride hexahydrate": _c("MgCl2·6H2O", "salt", ions={"Mg+2": 1, "Cl-": 2}, dH=-12.4, acid_eq=0, base_eq=0),
    "calcium chloride dihydrate": _c("CaCl2·2H2O", "salt", ions={"Ca+2": 1, "Cl-": 2}, dH=-45, acid_eq=0, base_eq=0),
    "ammonium chloride": _c("NH4Cl", "salt", acids={"ammonium": 1}, ions={"Cl-": 1}, dH=14.8, acid_eq=1, base_eq=0),
    "ammonium sulfate": _c("(NH4)2SO4", "salt", acids={"ammonium": 2, SULF: 1}, dH=6.6, acid_eq=2, base_eq=0),
    "potassium nitrate": _c("KNO3", "salt", ions={"K+": 1, "NO3-": 1}, dH=34.9, acid_eq=0, base_eq=0),
    "sodium nitrate": _c("NaNO3", "salt", ions={"Na+": 1, "NO3-": 1}, dH=20.5, acid_eq=0, base_eq=0),
    "sodium bicarbonate": _c("NaHCO3", "salt", acids={"carbonic acid": 1}, ions={"Na+": 1}, dH=19.1, acid_eq=1, base_eq=1),
    "sodium carbonate": _c("Na2CO3", "salt", acids={"carbonic acid": 1}, ions={"Na+": 2}, dH=-26.7, acid_eq=0, base_eq=2),
    "sodium acetate (anhydrous)": _c("CH3COONa", "salt", acids={"acetic acid": 1}, ions={"Na+": 1}, dH=-17.3, acid_eq=0, base_eq=1),
    "monosodium phosphate (anhydrous)": _c("NaH2PO4", "salt", acids={"phosphoric acid": 1}, ions={"Na+": 1}, dH=None, acid_eq=1, base_eq=1),
    "disodium phosphate (anhydrous)": _c("Na2HPO4", "salt", acids={"phosphoric acid": 1}, ions={"Na+": 2}, dH=None, acid_eq=1, base_eq=1),
    "trisodium phosphate (anhydrous)": _c("Na3PO4", "salt", acids={"phosphoric acid": 1}, ions={"Na+": 3}, dH=None, acid_eq=0, base_eq=2),
    "monopotassium phosphate": _c("KH2PO4", "salt", acids={"phosphoric acid": 1}, ions={"K+": 1}, dH=19.9, acid_eq=1, base_eq=1),
}


class CompoundStore:
    """Persistent list of compounds and ions, merged with the built-in starter set."""

    def __init__(self, locker, path=None):
        self.locker = locker
        import datadir
        self.path = path or datadir.path("compounds.json")
        self.data = {"version": SCHEMA_VERSION, "compounds": {}, "ions": {}}
        if os.path.exists(self.path):
            with open(self.path, encoding="utf-8") as f:
                self.data = json.load(f)
        changed = False
        for k, v in COMPOUND_SEED.items():
            if k not in self.data["compounds"]:
                self.data["compounds"][k] = v; changed = True
        for k, v in ION_SEED.items():
            if k not in self.data["ions"]:
                self.data["ions"][k] = v; changed = True
        for k, v in COMPOUND_SEED.items():          # add fields introduced after a file was first written
            rec = self.data["compounds"][k]
            for fld in ("density", "dH_soln_kJ", "acid_eq", "base_eq"):
                if fld not in rec:
                    rec[fld] = v.get(fld); changed = True
        if changed:
            self.save()

    _defer = False

    def save(self):
        if self._defer:
            return
        tmp = self.path + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=2, sort_keys=True, ensure_ascii=False)
        _atomic_replace(tmp, self.path)

    # ---- queries
    def names(self, kind=None):
        return sorted(n for n, c in self.data["compounds"].items() if kind in (None, c["kind"]))

    def get(self, name):
        return self.data["compounds"][name]

    def ion(self, ion_id):
        return self.data["ions"][ion_id]

    def search(self, text):
        t = text.lower().strip()
        return [n for n, c in self.data["compounds"].items()
                if t in n.lower() or t in c["formula"].lower() or any(t in a.lower() for a in c.get("aliases", []))]

    def suggest(self, text, n=5):
        """Closest names/aliases when a search finds nothing."""
        import difflib
        t = text.lower().strip()
        pool = {}
        for name, c in self.data["compounds"].items():
            for key in [name, c["formula"], *c.get("aliases", [])]:
                pool[key.lower()] = name
        return sorted({pool[k] for k in difflib.get_close_matches(t, list(pool), n=n, cutoff=0.5)})

    def masses(self, name):
        return formula_masses(self.get(name)["formula"])

    # ---- additions
    def add_ion(self, ion_id, charge, lambda0, source, verified=False):
        if not source.strip():
            raise CompoundError("A source is required.")
        self.data["ions"][ion_id] = {"charge": int(charge), "lambda0": float(lambda0), "source": source.strip(),
                                     "verified": bool(verified)}
        self.save()

    def add_compound(self, name, formula, kind, acids, ions, source, assay=1.0, note="", overwrite=False, density=None, dH_soln_kJ=None, acid_eq=0.0, base_eq=0.0, hazard=""):
        name = name.strip()
        if not name or not source.strip():
            raise CompoundError("A name and a source are required.")
        if name in self.data["compounds"] and not overwrite:
            raise CompoundError(f"'{name}' already exists.")
        formula_masses(formula)                               # raises if the formula cannot be parsed
        if not 0 < assay <= 1:
            raise CompoundError("Assay must be between 0 and 1.")
        for a in acids:
            if a not in self.locker.data["acids"]:
                raise CompoundError(f"Acid system '{a}' is not in the locker; add it there first.")
        for i in ions:
            if i not in self.data["ions"]:
                raise CompoundError(f"Ion '{i}' is unknown; add it with its charge and conductivity first.")
        if not acids and not ions:
            raise CompoundError("A compound must release at least one ion or belong to an acid system.")
        self.data["compounds"][name] = {"formula": formula, "kind": kind, "acids": dict(acids), "ions": dict(ions),
                                        "assay": float(assay), "density": density, "dH_soln_kJ": dH_soln_kJ, "acid_eq": acid_eq, "base_eq": base_eq, "note": note, "source": source.strip(),
                                        "verified": False, "hazard": hazard.strip()}
        self.save()


if __name__ == "__main__":
    for f in ("NaCl", "MgCl2·6H2O", "(NH4)2SO4", "H2SO4", "C6H8O7", "CaCl2·2H2O"):
        print(f, [round(x, 3) for x in formula_masses(f)])
