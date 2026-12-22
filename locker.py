"""Persistent chemical locker: species, acid-base systems, and Pitzer interaction parameters.

Every record carries provenance (source, date added, verified flag) so the database can
grow from user contributions without losing track of where numbers came from.

Storage is a single JSON file. Schema (version 1):
{
  "version": 1,
  "species":  {id: {name, formula, charge, aliases[], lambda0 (S cm2/mol, optional), ...meta}},
  "acids":    {name: {formula, aliases[], members[{id, charge}], steps[{pKa25, dH_kJ}], ...meta}},
  "binary":   {"cation|anion": {beta0, beta1, beta2, Cphi, T_ref, dT{param: d/dT}, T_range, I_max, ...meta}},
  "theta":    {"ionA|ionB": {theta, ...meta}},        # same-sign mixing
  "psi":      {"ionA|ionB|ionC": {psi, ...meta}}      # triple mixing
}
"""
import json
import os
import tempfile
from datetime import date

SCHEMA_VERSION = 1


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


class LockerError(ValueError):
    pass


def _key(*ids):
    return "|".join(sorted(ids))


def _meta(source, verified=False, note=""):
    if not source or not str(source).strip():
        raise LockerError("A source (citation, DOI, or 'user measurement') is required.")
    return {"source": str(source).strip(), "verified": bool(verified),
            "added": date.today().isoformat(), "note": note}


def _num(x, label):
    try:
        return float(x)
    except (TypeError, ValueError):
        raise LockerError(f"{label} must be a number, got {x!r}")


# --------------------------------------------------------------- seed data
# Starter values only. verified=False means: check against a primary source before research use.
def _seed():
    d = {"version": SCHEMA_VERSION, "species": {}, "acids": {}, "binary": {}, "theta": {}, "psi": {}}
    unv = lambda s: {"source": s, "verified": False, "added": "seed", "note": "starter value"}
    for sid, z, name in [("H+", 1, "hydrogen ion"), ("OH-", -1, "hydroxide"), ("Na+", 1, "sodium"),
                         ("K+", 1, "potassium"), ("Mg+2", 2, "magnesium"), ("Ca+2", 2, "calcium"),
                         ("Cl-", -1, "chloride"), ("SO4-2", -2, "sulfate"), ("HSO4-", -1, "bisulfate")]:
        d["species"][sid] = {"name": name, "formula": sid, "charge": z, "aliases": [], **unv("seed")}

    def acid(name, formula, ids, charges, pkas, dhs, src="CRC Handbook"):
        d["acids"][name] = {"formula": formula, "aliases": [],
                            "members": [{"id": i, "charge": c} for i, c in zip(ids, charges)],
                            "steps": [{"pKa25": p, "dH_kJ": h} for p, h in zip(pkas, dhs)], **unv(src)}
        for i, c in zip(ids, charges):
            d["species"].setdefault(i, {"name": i, "formula": i, "charge": c, "aliases": [], **unv(src)})

    acid("acetic acid", "CH3COOH", ["CH3COOH", "CH3COO-"], [0, -1], [4.76], [-0.4])
    acid("formic acid", "HCOOH", ["HCOOH", "HCOO-"], [0, -1], [3.75], [0.0])
    acid("carbonic acid", "H2CO3", ["H2CO3", "HCO3-", "CO3-2"], [0, -1, -2], [6.35, 10.33], [9.1, 14.9])
    acid("phosphoric acid", "H3PO4", ["H3PO4", "H2PO4-", "HPO4-2", "PO4-3"], [0, -1, -2, -3],
         [2.15, 7.20, 12.35], [-8.0, 3.6, 16.0])
    acid("citric acid", "H3Cit", ["H3Cit", "H2Cit-", "HCit-2", "Cit-3"], [0, -1, -2, -3],
         [3.13, 4.76, 6.40], [4.1, 2.2, -3.0])
    acid("ammonium", "NH4+", ["NH4+", "NH3"], [1, 0], [9.25], [52.2])
    acid("sulfuric acid (2nd step)", "H2SO4", ["HSO4-", "SO4-2"], [-1, -2], [1.99], [-22.0],
         "literature; 1st dissociation treated as complete")
    # Pitzer binary parameters at 25 C (NaCl: Pitzer & Mayorga 1973; HCl: Pitzer 1991) - verify before use
    d["binary"]["Na+|Cl-"] = {"beta0": 0.0765, "beta1": 0.2664, "beta2": 0.0, "Cphi": 0.00127,
                              "T_ref": 298.15, "dT": {}, "T_range": [273.15, 373.15], "I_max": 6.0,
                              **unv("Pitzer & Mayorga 1973")}
    d["binary"]["H+|Cl-"] = {"beta0": 0.1775, "beta1": 0.2945, "beta2": 0.0, "Cphi": 0.0008,
                             "T_ref": 298.15, "dT": {}, "T_range": [273.15, 373.15], "I_max": 6.0,
                             **unv("Pitzer 1991")}
    # --- Pitzer parameters for the H-Na-Cl-SO4-HSO4-OH system at 25 C.
    # Entered from recalled published tables (Pitzer 1991 and related); NOT yet checked against the
    # originals. Parameter sets are fitted together with a specific K(HSO4-), so do not mix sets.
    pz = lambda src: {"source": src, "verified": False, "added": "seed", "note": "starter value; confirm"}
    def binp(c, a, b0, b1, cphi, src, b2=0.0, imax=6.0):
        d["binary"][f"{c}|{a}"] = {"beta0": b0, "beta1": b1, "beta2": b2, "Cphi": cphi, "T_ref": 298.15,
                                   "dT": {}, "T_range": [288.15, 308.15], "I_max": imax, **pz(src)}
    binp("Na+", "SO4-2", 0.01869, 1.099, 0.00569, "Pitzer & Mayorga 1973")
    binp("H+", "SO4-2", 0.0298, 0.0, 0.0438, "Pitzer 1991")
    binp("H+", "HSO4-", 0.2065, 0.5556, 0.0, "Pitzer 1991")
    binp("Na+", "HSO4-", 0.0454, 0.398, 0.0, "Pitzer 1991")
    binp("Na+", "OH-", 0.0864, 0.253, 0.0044, "Pitzer 1991")
    for pair, v, src in [(("H+", "Na+"), 0.036, "Pitzer 1991"), (("Cl-", "SO4-2"), 0.02, "Pitzer 1991"),
                         (("Cl-", "HSO4-"), -0.006, "Pitzer 1991"), (("Cl-", "OH-"), -0.050, "Pitzer 1991"),
                         (("OH-", "SO4-2"), -0.013, "Pitzer 1991")]:
        d["theta"][_key(*pair)] = {"theta": v, **pz(src)}
    d["psi"][_key("H+", "Na+", "Cl-")] = {"psi": -0.004, **pz("Pitzer 1991")}
    return d


class Locker:
    def __init__(self, path="locker.json"):
        self.path = path
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                self.data = json.load(f)
            if self.data.get("version") != SCHEMA_VERSION:
                raise LockerError(f"Unsupported locker version {self.data.get('version')}")
        else:
            self.data = _seed()
            self.save()
        self._merge_seed()

    def _merge_seed(self):
        """Add any starter records missing from an older locker file; never overwrites existing ones."""
        changed = False
        for table, recs in _seed().items():
            if table == "version":
                continue
            for k, rec in recs.items():
                if k not in self.data[table]:
                    self.data[table][k] = rec
                    changed = True
        if changed:
            self.save()

    # ----------------------------------------------------------- persistence
    _defer = False

    def save(self):
        if self._defer:
            return
        d = os.path.dirname(os.path.abspath(self.path))
        fd, tmp = tempfile.mkstemp(dir=d, suffix=".tmp")
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=2, sort_keys=True)
        _atomic_replace(tmp, self.path)  # atomic where possible; retries if OneDrive holds the file

    # ----------------------------------------------------------- search
    def search(self, query, kinds=("acids", "species")):
        q = query.lower().strip()
        hits = []
        for kind in kinds:
            for name, rec in self.data[kind].items():
                fields = [name, rec.get("name", ""), rec.get("formula", "")] + rec.get("aliases", [])
                if any(q in str(f).lower() for f in fields):
                    hits.append((kind, name))
        return hits

    # ----------------------------------------------------------- adding records
    def _put(self, table, key, rec, overwrite):
        if key in self.data[table] and not overwrite:
            raise LockerError(f"{table[:-1] if table.endswith('s') else table} '{key}' already exists; "
                              "pass overwrite=True to replace it.")
        self.data[table][key] = rec
        self.save()

    def add_species(self, sid, name, charge, source, aliases=(), lambda0=None,
                    verified=False, overwrite=False):
        rec = {"name": name, "formula": sid, "charge": int(charge), "aliases": list(aliases),
               **_meta(source, verified)}
        if lambda0 is not None:
            rec["lambda0"] = _num(lambda0, "lambda0")
        self._put("species", sid, rec, overwrite)

    def add_acid(self, name, formula, members, pKas, source, dH_kJ=None, aliases=(),
                 verified=False, overwrite=False):
        """members: [(species_id, charge), ...] from most to least protonated."""
        if len(members) != len(pKas) + 1:
            raise LockerError(f"{len(pKas)} pKa values need {len(pKas) + 1} members, got {len(members)}.")
        charges = [int(c) for _, c in members]
        if any(charges[i] - 1 != charges[i + 1] for i in range(len(charges) - 1)):
            raise LockerError("Each successive member must have charge one lower (one proton lost).")
        pk = [_num(p, "pKa") for p in pKas]
        if any(pk[i] > pk[i + 1] for i in range(len(pk) - 1)):
            raise LockerError("pKa values should increase with each successive dissociation.")
        dh = [_num(h, "dH") for h in (dH_kJ or [0.0] * len(pk))]
        if len(dh) != len(pk):
            raise LockerError("dH_kJ needs one value per pKa.")
        rec = {"formula": formula, "aliases": list(aliases),
               "members": [{"id": i, "charge": int(c)} for i, c in members],
               "steps": [{"pKa25": p, "dH_kJ": h} for p, h in zip(pk, dh)], **_meta(source, verified)}
        self._put("acids", name.lower(), rec, overwrite)
        for i, c in members:  # ensure every member exists as a species (needed for Pitzer lookups)
            if i not in self.data["species"]:
                self.data["species"][i] = {"name": i, "formula": i, "charge": int(c), "aliases": [],
                                           **_meta(source, verified)}
        self.save()

    def add_polymers(self, acid_name, ref, polymers, source, verified=False):
        """Attach polynuclear species to an acid system (e.g. molybdate).
        ref: id of the reference monomer in the system (e.g. 'MoO4-2').
        polymers: [{'id','charge','n','h','logb'}]: n ref + h H+ <=> species + (h - charge_gap) H2O (water activity 1),
        logb = overall formation constant at 25 C, I = 0 (no temperature dependence is applied)."""
        a = self.data["acids"][acid_name.lower()]
        if ref not in [m["id"] for m in a["members"]]:
            raise LockerError(f"{ref} is not a member of {acid_name}.")
        for p in polymers:
            if not {"id", "charge", "n", "h", "logb"} <= set(p):
                raise LockerError("Each polymer needs id, charge, n, h, logb.")
            if p["id"] not in self.data["species"]:
                self.data["species"][p["id"]] = {"name": p["id"], "formula": p["id"], "charge": int(p["charge"]),
                                                  "aliases": [], **_meta(source, verified)}
        a["polymer_ref"] = ref
        a["polymers"] = [dict(p) for p in polymers]
        a["polymer_source"] = source
        self.save()

    def add_binary(self, cation, anion, beta0, beta1, Cphi, source, beta2=0.0, T_ref=298.15,
                   dT=None, T_range=(273.15, 323.15), I_max=None, verified=False, overwrite=False):
        """Pitzer cation-anion interaction. dT: {'beta0': d/dT, ...} for temperature dependence."""
        zc, za = self._charge(cation), self._charge(anion)
        if zc <= 0 or za >= 0:
            raise LockerError(f"Binary needs (cation, anion); got charges {zc:+d} and {za:+d}.")
        rec = {"beta0": _num(beta0, "beta0"), "beta1": _num(beta1, "beta1"),
               "beta2": _num(beta2, "beta2"), "Cphi": _num(Cphi, "Cphi"),
               "T_ref": _num(T_ref, "T_ref"), "dT": dT or {}, "T_range": list(T_range),
               "I_max": I_max, **_meta(source, verified)}
        if (abs(zc) == 2 and abs(za) == 2) and rec["beta2"] == 0.0:
            rec["note"] += " 2:2 electrolyte: beta2 (ion-pairing term) is normally required."
        self._put("binary", f"{cation}|{anion}", rec, overwrite)

    def add_theta(self, ion_a, ion_b, theta, source, verified=False, overwrite=False):
        if self._charge(ion_a) * self._charge(ion_b) <= 0 or ion_a == ion_b:
            raise LockerError("theta applies to two different ions of the same sign.")
        self._put("theta", _key(ion_a, ion_b), {"theta": _num(theta, "theta"), **_meta(source, verified)},
                  overwrite)

    def add_psi(self, ion_a, ion_b, ion_c, psi, source, verified=False, overwrite=False):
        zs = [self._charge(i) for i in (ion_a, ion_b, ion_c)]
        if len(set((ion_a, ion_b, ion_c))) != 3 or sorted(z > 0 for z in zs) not in ([False, True, True], [False, False, True]):
            raise LockerError("psi needs three distinct ions: two of one sign and one of the other.")
        self._put("psi", _key(ion_a, ion_b, ion_c), {"psi": _num(psi, "psi"), **_meta(source, verified)},
                  overwrite)

    def _charge(self, sid):
        if sid not in self.data["species"]:
            raise LockerError(f"Unknown species '{sid}'. Add it with add_species() first.")
        return self.data["species"][sid]["charge"]

    # ----------------------------------------------------------- queries for the engine/UI
    def acid_record(self, name):
        a = self.data["acids"][name.lower()]
        return {"formula": a["formula"], "n": len(a["steps"]),
                "pKa": [s["pKa25"] for s in a["steps"]], "dH": [s["dH_kJ"] for s in a["steps"]],
                "top_charge": a["members"][0]["charge"], "source": a["source"]}

    def binary(self, cation, anion):
        return self.data["binary"].get(f"{cation}|{anion}")

    def missing_parameters(self, species_ids):
        """List the Pitzer parameters a mixture needs but the locker lacks, so the UI can
        prompt the user to supply them (with sources) instead of silently guessing."""
        ions = [s for s in species_ids if self.data["species"].get(s, {}).get("charge", 0) != 0]
        cats = [i for i in ions if self._charge(i) > 0]
        ans = [i for i in ions if self._charge(i) < 0]
        missing = []
        for c in cats:
            for a in ans:
                if f"{c}|{a}" not in self.data["binary"]:
                    missing.append(("binary", c, a))
        for group in (cats, ans):
            for x in range(len(group)):
                for y in range(x + 1, len(group)):
                    if _key(group[x], group[y]) not in self.data["theta"]:
                        missing.append(("theta", group[x], group[y]))
        return missing

    def out_of_range(self, cation, anion, I, T_K):
        b = self.binary(cation, anion)
        if not b:
            return ["no parameters"]
        warn = []
        if b["I_max"] is not None and I > b["I_max"]:
            warn.append(f"I = {I:g} exceeds validated maximum {b['I_max']:g} for {cation}|{anion}")
        if not (b["T_range"][0] <= T_K <= b["T_range"][1]):
            warn.append(f"T = {T_K:g} K outside validated range for {cation}|{anion}")
        if not b["verified"]:
            warn.append(f"{cation}|{anion} parameters are marked unverified")
        return warn

    # ----------------------------------------------------------- share / merge
    def export_json(self, path):
        with open(path, "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=2, sort_keys=True)

    def import_json(self, path, on_conflict="skip"):
        """Merge another locker file. on_conflict: 'skip' (keep mine) or 'replace'. Returns counts."""
        with open(path, encoding="utf-8") as f:
            other = json.load(f)
        if other.get("version") != SCHEMA_VERSION:
            raise LockerError("Incompatible locker version.")
        added = replaced = skipped = 0
        for table in ("species", "acids", "binary", "theta", "psi"):
            for k, rec in other.get(table, {}).items():
                if k in self.data[table]:
                    if on_conflict == "replace":
                        self.data[table][k] = rec
                        replaced += 1
                    else:
                        skipped += 1
                else:
                    self.data[table][k] = rec
                    added += 1
        self.save()
        return {"added": added, "replaced": replaced, "skipped": skipped}


if __name__ == "__main__":
    import tempfile as _t
    L = Locker(os.path.join(_t.mkdtemp(), "locker.json"))
    print(L.search("sulf"))
    L.add_species("Ba+2", "barium", 2, "demo")
    L.add_binary("Ba+2", "Cl-", 0.2628, 1.4963, -0.01938, "Pitzer 1991 (demo)")
    print(L.missing_parameters(["Na+", "Cl-", "SO4-2", "Mg+2"]))
    print(L.out_of_range("Na+", "Cl-", 8.0, 298.15))
    try:
        L.add_binary("Cl-", "Na+", 0, 0, 0, "bad order")
    except LockerError as e:
        print("rejected:", e)
