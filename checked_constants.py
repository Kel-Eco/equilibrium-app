"""Constants that were compared with a published table, and what each one was compared with.

apply(locker, store) runs at every start, after extra_chemicals.install(). For the built-in records it
  - replaces a starter value where the published table is more precise or different, and
  - records which source each value was checked against ("ref", a key in references.py).
"Checked" means the number was read from the source named and agrees with it (conductivities: within 4 %). It does not mean
the constant was measured or critically evaluated here. Anything without a "ref" is still a value entered from memory.
"""
NIST, CRC, AQ, CREA, PARK, WEARE = "Goldberg2002", "CRC84pKa", "VanysekPhreeqc", "MoSpeciation", "Parker1965", "HMW1984"

# acid system: [(pKa at 25 C, source, dH kJ/mol, source), ...] one tuple per proton
ACIDS = {
    "acetic acid": [(4.756, NIST, -0.41, NIST)],
    "ammonium": [(9.245, NIST, 51.95, NIST)],
    "boric acid": [(9.237, NIST, 13.8, NIST)],
    "carbonic acid": [(6.351, NIST, 9.15, NIST), (10.329, NIST, 14.70, NIST)],
    "citric acid": [(3.128, NIST, 4.07, NIST), (4.761, NIST, 2.23, NIST), (6.396, NIST, -3.38, NIST)],
    "oxalic acid": [(1.27, NIST, -3.9, NIST), (4.266, NIST, 7.00, NIST)],
    "phosphoric acid": [(2.148, NIST, -8.0, NIST), (7.198, NIST, 3.6, NIST), (12.35, NIST, 16.0, NIST)],
    "phthalic acid": [(2.950, NIST, -2.70, NIST), (5.408, NIST, -2.17, NIST)],
    "sulfuric acid (2nd step)": [(1.987, NIST, -22.4, NIST)],
    "tartaric acid": [(3.036, NIST, 3.19, NIST), (4.366, NIST, 0.93, NIST)],
    "tris": [(8.072, NIST, 47.45, NIST)],
    "hydrofluoric acid": [(3.20, CRC, -13.0, None)],
    "formic acid": [(3.75, CRC, 0.0, None)],
    "molybdate": [(3.65, CREA, 0.0, None), (4.47, CREA, 0.0, None)],
    "ascorbic acid": [(4.17, None, 0.0, None), (11.57, None, 0.0, None)],
}
# Mo7 species: one self-consistent infinite-dilution set
MO7 = {"Mo7O24-6": 51.93, "HMo7O24-5": 58.90, "H2Mo7O24-4": 64.63, "H3Mo7O24-3": 68.68}

# ion: limiting molar conductivity, S cm2/mol
IONS = {"H+": 349.8, "Li+": 38.7, "Na+": 50.1, "K+": 73.5, "NH4+": 73.5, "Mg+2": 106.1, "Ca+2": 119.0, "OH-": 198.0, "F-": 54.4,
        "Cl-": 76.3, "Br-": 78.1, "I-": 76.8, "NO3-": 71.5, "HCO3-": 44.5, "CO3-2": 138.6, "HSO4-": 52.0, "SO4-2": 160.0,
        "H2PO4-": 36.0, "HPO4-2": 114.0, "PO4-3": 207.0, "CH3COO-": 40.9, "HCOO-": 54.6, "H2Cit-": 30.0, "Cit-3": 210.6,
        "HOx-": 40.2, "Ox-2": 148.3, "Phth-2": 104.6, "Tart-2": 119.3}

# compound: heat of solution at infinite dilution, kJ/mol
HEATS = {"formic acid": -0.86, "acetic acid (glacial)": -1.51, "ammonium chloride": 14.78, "ammonium nitrate": 25.69,
         "ammonium acetate": -2.38, "lithium chloride": -37.03, "sodium hydroxide": -44.51, "sodium fluoride": 0.91,
         "sodium chloride": 3.88, "sodium acetate (anhydrous)": -17.32, "sodium iodide": -7.53, "potassium hydroxide": -57.61,
         "potassium chloride": 17.22, "potassium bromide": 19.87, "potassium iodide": 20.33, "potassium nitrate": 34.89,
         "potassium acetate": -15.33}

BINARY = ["Na+|Cl-", "Na+|HSO4-", "Na+|OH-"]
THETA = ["Cl-|HSO4-", "Cl-|OH-", "Cl-|SO4-2", "H+|Na+", "OH-|SO4-2"]
PSI = [("H+", "Na+", "Cl-", -0.004), ("H+", "Na+", "HSO4-", -0.0129), ("HSO4-", "SO4-2", "Na+", -0.0094), ("HSO4-", "Cl-", "H+", 0.013),
       ("HSO4-", "Cl-", "Na+", -0.006), ("SO4-2", "Cl-", "Na+", 0.0014), ("SO4-2", "OH-", "Na+", -0.009), ("Cl-", "OH-", "Na+", -0.006)]


def apply(locker, store):
    """Update the built-in records. Returns True if anything changed (then both files are saved once)."""
    changed = False

    def put(rec, key, val):
        nonlocal changed
        if rec.get(key) != val:
            rec[key] = val
            changed = True

    for name, rows in ACIDS.items():
        a = locker.data["acids"].get(name)
        if not a or len(a["steps"]) != len(rows):
            continue
        for s, (pk, pref, dh, href) in zip(a["steps"], rows):
            put(s, "pKa25", pk); put(s, "pKa_ref", pref); put(s, "dH_kJ", dh); put(s, "dH_ref", href)
        put(a, "verified", all(r[1] for r in rows))
        refs = sorted({r for row in rows for r in (row[1], row[3]) if r})
        if refs:
            put(a, "source", ", ".join(refs))
    mo = locker.data["acids"].get("molybdate")
    for p in (mo or {}).get("polymers", []):
        if p["id"] in MO7:
            put(p, "logb", MO7[p["id"]]); put(p, "ref", CREA)
    for i, lam in IONS.items():
        if i in store.data["ions"]:
            r = store.data["ions"][i]
            put(r, "lambda0", lam); put(r, "ref", AQ); put(r, "verified", True); put(r, "source", AQ)
    for n, dh in HEATS.items():
        if n in store.data["compounds"]:
            r = store.data["compounds"][n]
            put(r, "dH_soln_kJ", dh); put(r, "dH_ref", PARK)
    key = lambda *ids: "|".join(sorted(ids))
    for k in BINARY:
        r = locker.data["binary"].get(k)
        if r:
            put(r, "verified", True); put(r, "ref", WEARE); put(r, "source", WEARE)
    for a, b, c, v in PSI:
        r = locker.data["psi"].setdefault(key(a, b, c), {"added": "seed", "note": ""})
        put(r, "psi", v); put(r, "verified", True); put(r, "ref", WEARE); put(r, "source", WEARE)
    for k in THETA:
        r = locker.data["theta"].get(k)
        if r:
            put(r, "verified", True); put(r, "ref", WEARE); put(r, "source", WEARE)
    if changed:
        locker.save(); store.save()
    return changed


def table(locker, store):
    """Rows for the 'where every constant comes from' table."""
    rows = []
    add = lambda kind, what, val, unit, ref: rows.append(
        {"type": kind, "constant": what, "value": f"{val:g}", "unit": unit, "checked": "yes" if ref else "not yet", "source": ref or "entered from memory"})
    for n, a in sorted(locker.data["acids"].items()):
        for i, s in enumerate(a["steps"], 1):
            add("acid", f"{n}: pKa{i}", s["pKa25"], "", s.get("pKa_ref"))
            add("acid", f"{n}: heat of ionization {i}", s["dH_kJ"], "kJ/mol", s.get("dH_ref"))
        for p in a.get("polymers", []):
            add("acid", f"{p['id']}: log beta", p["logb"], "", p.get("ref"))
    for i, r in sorted(store.data["ions"].items()):
        if r["lambda0"]:
            add("ion conductivity", i, r["lambda0"], "S cm\u00b2/mol", r.get("ref"))
    for n, c in sorted(store.data["compounds"].items()):
        if c.get("dH_soln_kJ") is not None:
            add("heat of solution", n, c["dH_soln_kJ"], "kJ/mol", c.get("dH_ref"))
    for t, fields in (("binary", ("beta0", "beta1", "Cphi")), ("theta", ("theta",)), ("psi", ("psi",))):
        for k, r in sorted(locker.data[t].items()):
            for f in fields:
                add("Pitzer", f"{k}: {f}", r[f], "", r.get("ref"))
    return rows


def unchecked_in(res, beaker):
    """Values used for THIS result that have not been checked: list of (description, equation node)."""
    out, store, L = [], beaker.store, beaker.locker
    T_matters = abs(res["T"] - 25.0) > 2.0
    sp = {r["species"]: r["mol/kg water"] for r in res["species"]}
    for name in sorted(a for a, v in beaker.acids.items() if v > 0):
        a = L.data["acids"][name]
        tot = beaker.acids[name] / res["water_kg"]
        for i, s in enumerate(a["steps"]):
            m1, m2 = a["members"][i]["id"], a["members"][i + 1]["id"]
            if min(sp.get(m1, 0), sp.get(m2, 0)) < 1e-4 * tot:      # this step does not affect the mixture
                continue
            if not s.get("pKa_ref"):
                out.append((f"pKa{i + 1} of {name} ({s['pKa25']:g})", "pka"))
            if T_matters and not s.get("dH_ref"):
                out.append((f"how pKa{i + 1} of {name} changes with temperature", "pka"))
    tot_k = sum((store.ion(i)["lambda0"] or 0) * m for i, m in sp.items() if i in store.data["ions"]) or 1.0
    for i, m in sp.items():
        r = store.data["ions"].get(i)
        if r and r["lambda0"] and not r.get("ref") and r["lambda0"] * m / tot_k > 0.01:
            out.append((f"conductivity of {i} ({r['lambda0']:g} S cm\u00b2/mol)", "lambda0"))
    if res["model"] == "Pitzer":
        for k, r in L.data["binary"].items():
            if not r.get("ref") and all(sp.get(x, 0) > 1e-4 for x in k.split("|")):
                out.append((f"Pitzer interaction values for {k.replace('|', ' and ')}", "binary"))
    for n in dict.fromkeys(a["compound"] for a in res.get("adds", [])):
        c = store.data["compounds"].get(n)
        big = sum(abs((a["dH"] or 0) * a["mol"]) for a in res["adds"] if a["compound"] == n) > 0.4 * res["water_kg"] * 1   # about 0.1 K
        if c and c.get("dH_soln_kJ") is not None and not c.get("dH_ref") and big:
            out.append((f"heat of solution of {n} ({c['dH_soln_kJ']:g} kJ/mol)", "heat"))
    return out
