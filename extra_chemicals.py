"""Wider starter set for the chemical locker, plus common-name aliases.

install(locker, store) is safe to run on every start: it only adds what is missing and never overwrites
anything you or the app already stored. All constants here are typical textbook values entered from memory
(CRC-type tables). They are marked unverified; check before research use. Heats of solution that are not
listed are left empty, and the app then says the temperature change is underestimated.

Not included on purpose: molybdate / molybdic acid and phosphomolybdate. They form polymeric species
(for example heptamolybdate) whose distribution depends on pH and concentration, and this model has no
parameters for them yet. Adding a simple monomeric salt would give misleading answers.
"""
SRC = "textbook value entered from memory (CRC-type); unverified"
SULF = "sulfuric acid (2nd step)"

# (name, formula, members [(id, charge)], pKas, dH_kJ per step)
ACIDS = [
    ("hydrofluoric acid", "HF", [("HF", 0), ("F-", -1)], [3.17], [-13.0]),
    ("oxalic acid", "H2C2O4", [("H2Ox", 0), ("HOx-", -1), ("Ox-2", -2)], [1.25, 4.27], [0.0, 0.0]),
    ("boric acid", "H3BO3", [("H3BO3", 0), ("H2BO3-", -1)], [9.24], [13.8]),
    ("tartaric acid", "H2C4H4O6", [("H2Tart", 0), ("HTart-", -1), ("Tart-2", -2)], [2.98, 4.34], [0.0, 0.0]),
    ("ascorbic acid", "H2C6H6O6", [("H2Asc", 0), ("HAsc-", -1), ("Asc-2", -2)], [4.17, 11.57], [0.0, 0.0]),
    ("phthalic acid", "H2C8H4O4", [("H2Phth", 0), ("HPhth-", -1), ("Phth-2", -2)], [2.95, 5.41], [0.0, 0.0]),
    ("molybdate", "MoO4(2-)", [("H2MoO4", 0), ("HMoO4-", -1), ("MoO4-2", -2)], [3.65, 4.47], [0.0, 0.0]),
    ("tris", "C4H11NO3", [("TrisH+", 1), ("Tris", 0)], [8.07], [47.5]),
]

# (id, charge, lambda0 S cm2/mol, note)
IONS = [
    ("Br-", -1, 78.1, ""), ("I-", -1, 76.8, ""), ("ClO4-", -1, 67.3, ""), ("F-", -1, 54.4, ""), ("Li+", 1, 38.7, ""),
    ("HF", 0, 0.0, ""), ("H2Ox", 0, 0.0, ""), ("HOx-", -1, 40.2, ""), ("Ox-2", -2, 148.6, ""),
    ("H3BO3", 0, 0.0, ""), ("H2BO3-", -1, 40.0, "rough estimate"),
    ("H2Tart", 0, 0.0, ""), ("HTart-", -1, 33.0, "rough estimate"), ("Tart-2", -2, 120.0, "rough estimate"),
    ("H2Asc", 0, 0.0, ""), ("HAsc-", -1, 30.0, "rough estimate"), ("Asc-2", -2, 100.0, "rough estimate"),
    ("H2Phth", 0, 0.0, ""), ("HPhth-", -1, 33.0, "rough estimate"), ("Phth-2", -2, 100.0, "rough estimate"),
    ("H2MoO4", 0, 0.0, ""), ("HMoO4-", -1, 50.0, "rough estimate"), ("MoO4-2", -2, 149.0, "from 1/2 MoO4 = 74.5 S cm2/eq; unverified"),
    ("Mo7O24-6", -6, 240.0, "rough estimate"), ("HMo7O24-5", -5, 200.0, "rough estimate"),
    ("H2Mo7O24-4", -4, 160.0, "rough estimate"), ("H3Mo7O24-3", -3, 120.0, "rough estimate"),
    ("SbOTart-", -1, 35.0, "rough estimate; antimonyl tartrate complex treated as one inert anion"),
    ("TrisH+", 1, 29.0, "rough estimate"), ("Tris", 0, 0.0, ""),
]

# Mo(VI): n MoO4(2-) + h H+ <=> species; log beta (25 C, I = 0) from the Mo.pdf compilation; unverified. Note: pKa values of the monomer
# ladder are 8.12 - 4.47 = 3.65 and 4.47 (log K1 = 4.47, log beta2 = 8.12). Mo7O24 protonation steps 4.4, 3.5, 2.5.
MO_POLYMERS = [
    {"id": "Mo7O24-6", "charge": -6, "n": 7, "h": 8, "logb": 51.93},
    {"id": "HMo7O24-5", "charge": -5, "n": 7, "h": 9, "logb": 56.33},
    {"id": "H2Mo7O24-4", "charge": -4, "n": 7, "h": 10, "logb": 59.83},
    {"id": "H3Mo7O24-3", "charge": -3, "n": 7, "h": 11, "logb": 62.33},
]
A = lambda **k: k           # readability
# name: dict(formula, kind, acids, ions, assay, density, dH, acid_eq, base_eq, aliases, note)
COMPOUNDS = {
    # ---- acids
    "hydrobromic acid (48 wt%)": dict(formula="HBr", kind="acid", ions={"Br-": 1}, assay=0.48, density=1.49, acid_eq=1, aliases=["HBr"]),
    "perchloric acid (70 wt%)": dict(formula="HClO4", kind="acid", ions={"ClO4-": 1}, assay=0.70, density=1.67, acid_eq=1,
                                     aliases=["HClO4"], note="strong oxidiser; handle with care"),
    "hydrofluoric acid (48 wt%)": dict(formula="HF", kind="acid", acids={"hydrofluoric acid": 1}, assay=0.48, density=1.15, acid_eq=1,
                                       aliases=["HF"], note="very toxic; etches glass"),
    "oxalic acid dihydrate": dict(formula="H2C2O4·2H2O", kind="acid", acids={"oxalic acid": 1}, acid_eq=2),
    "L-ascorbic acid": dict(formula="C6H8O6", kind="acid", acids={"ascorbic acid": 1}, acid_eq=1, aliases=["vitamin C"]),
    "boric acid": dict(formula="H3BO3", kind="acid", acids={"boric acid": 1}, acid_eq=1, dH=22.3),
    "tartaric acid": dict(formula="C4H6O6", kind="acid", acids={"tartaric acid": 1}, acid_eq=2),
    "citric acid monohydrate": dict(formula="C6H8O7·H2O", kind="acid", acids={"citric acid": 1}, acid_eq=3),
    # ---- bases
    "lithium hydroxide": dict(formula="LiOH", kind="base", ions={"Li+": 1}, base_eq=1, dH=-23.6),
    "tris base": dict(formula="C4H11NO3", kind="base", acids={"tris": 1}, base_eq=1, aliases=["trizma", "tris(hydroxymethyl)aminomethane"]),
    # ---- molybdate and antimony (orthophosphate reagents)
    "ammonium heptamolybdate tetrahydrate": dict(formula="(NH4)6Mo7O24\u00b74H2O", kind="salt", acids={"ammonium": 6, "molybdate": 7},
        acid_eq=6, aliases=["ammonium molybdate", "ammonium paramolybdate", "AHM", "(NH4)6Mo7O24"],
        note="supplies 7 Mo and 6 NH4+ per formula unit"),
    "sodium molybdate dihydrate": dict(formula="Na2MoO4\u00b72H2O", kind="salt", acids={"molybdate": 1}, ions={"Na+": 2},
        base_eq=2, aliases=["sodium molybdate", "Na2MoO4"]),
    "potassium antimonyl tartrate hemihydrate": dict(formula="K(SbO)C4H4O6\u00b70.5H2O", kind="salt",
        ions={"K+": 1, "SbOTart-": 1}, aliases=["potassium antimony tartrate", "antimony potassium tartrate", "tartar emetic"],
        note="Sb(III)-tartrate complex treated as a single inert anion; no hydrolysis or dissociation modelled; toxic"),
    # ---- salts
    "sodium bromide": dict(formula="NaBr", kind="salt", ions={"Na+": 1, "Br-": 1}, dH=-0.6),
    "potassium bromide": dict(formula="KBr", kind="salt", ions={"K+": 1, "Br-": 1}, dH=19.9),
    "sodium iodide": dict(formula="NaI", kind="salt", ions={"Na+": 1, "I-": 1}, dH=-7.5),
    "potassium iodide": dict(formula="KI", kind="salt", ions={"K+": 1, "I-": 1}, dH=20.3),
    "lithium chloride": dict(formula="LiCl", kind="salt", ions={"Li+": 1, "Cl-": 1}, dH=-37.0),
    "sodium perchlorate": dict(formula="NaClO4", kind="salt", ions={"Na+": 1, "ClO4-": 1}, dH=13.9),
    "sodium fluoride": dict(formula="NaF", kind="salt", acids={"hydrofluoric acid": 1}, ions={"Na+": 1}, base_eq=1),
    "ammonium fluoride": dict(formula="NH4F", kind="salt", acids={"ammonium": 1, "hydrofluoric acid": 1}, base_eq=1, acid_eq=1),
    "potassium sulfate": dict(formula="K2SO4", kind="salt", acids={SULF: 1}, ions={"K+": 2}, dH=23.8),
    "sodium sulfate decahydrate": dict(formula="Na2SO4·10H2O", kind="salt", acids={SULF: 1}, ions={"Na+": 2}),
    "calcium nitrate tetrahydrate": dict(formula="Ca(NO3)2·4H2O", kind="salt", ions={"Ca+2": 1, "NO3-": 2}),
    "ammonium nitrate": dict(formula="NH4NO3", kind="salt", acids={"ammonium": 1}, ions={"NO3-": 1}, acid_eq=1, dH=25.7),
    "ammonium acetate": dict(formula="CH3COONH4", kind="salt", acids={"ammonium": 1, "acetic acid": 1}, acid_eq=1, base_eq=1),
    "ammonium bicarbonate": dict(formula="NH4HCO3", kind="salt", acids={"ammonium": 1, "carbonic acid": 1}, acid_eq=1, base_eq=1),
    "ammonium carbonate": dict(formula="(NH4)2CO3", kind="salt", acids={"ammonium": 2, "carbonic acid": 1}, acid_eq=2, base_eq=2),
    "monoammonium phosphate": dict(formula="NH4H2PO4", kind="salt", acids={"ammonium": 1, "phosphoric acid": 1}, acid_eq=1, base_eq=1,
                                   aliases=["ammonium dihydrogen phosphate"]),
    "diammonium phosphate": dict(formula="(NH4)2HPO4", kind="salt", acids={"ammonium": 2, "phosphoric acid": 1}, acid_eq=1, base_eq=1,
                                 aliases=["ammonium hydrogen phosphate"]),
    "potassium bicarbonate": dict(formula="KHCO3", kind="salt", acids={"carbonic acid": 1}, ions={"K+": 1}, acid_eq=1, base_eq=1),
    "potassium carbonate": dict(formula="K2CO3", kind="salt", acids={"carbonic acid": 1}, ions={"K+": 2}, base_eq=2),
    "potassium acetate": dict(formula="CH3COOK", kind="salt", acids={"acetic acid": 1}, ions={"K+": 1}, base_eq=1),
    "sodium formate": dict(formula="HCOONa", kind="salt", acids={"formic acid": 1}, ions={"Na+": 1}, base_eq=1),
    "dipotassium phosphate": dict(formula="K2HPO4", kind="salt", acids={"phosphoric acid": 1}, ions={"K+": 2}, acid_eq=1, base_eq=1),
    "tripotassium phosphate": dict(formula="K3PO4", kind="salt", acids={"phosphoric acid": 1}, ions={"K+": 3}, base_eq=2),
    "trisodium citrate dihydrate": dict(formula="Na3C6H5O7·2H2O", kind="salt", acids={"citric acid": 1}, ions={"Na+": 3}, base_eq=3,
                                        aliases=["sodium citrate"]),
    "potassium hydrogen phthalate": dict(formula="C8H5KO4", kind="salt", acids={"phthalic acid": 1}, ions={"K+": 1}, acid_eq=1, base_eq=1,
                                         aliases=["KHP", "potassium biphthalate"]),
    "tris hydrochloride": dict(formula="C4H11NO3·HCl", kind="salt", acids={"tris": 1}, ions={"Cl-": 1}, acid_eq=1,
                               aliases=["tris-HCl", "trizma HCl"]),
}

# common names that people type for chemicals the locker already has
ALIASES = {
    "ammonia solution (28 wt% as NH3)": ["ammonium hydroxide", "NH4OH", "aqueous ammonia", "ammonia water", "ammonia", "NH3"],
    "hydrochloric acid (37 wt%)": ["HCl", "muriatic acid"],
    "nitric acid (69 wt%)": ["HNO3"], "sulfuric acid (98 wt%)": ["H2SO4", "oil of vitriol"],
    "phosphoric acid (85 wt%)": ["H3PO4"], "acetic acid (glacial)": ["vinegar acid", "ethanoic acid", "HAc"],
    "sodium hydroxide": ["caustic soda", "lye"], "potassium hydroxide": ["caustic potash"],
    "sodium bicarbonate": ["baking soda", "sodium hydrogen carbonate"], "sodium carbonate": ["soda ash"],
    "sodium chloride": ["table salt", "salt"], "magnesium sulfate (anhydrous)": ["epsom salt"],
    "monosodium phosphate (anhydrous)": ["sodium dihydrogen phosphate", "monobasic sodium phosphate"],
    "disodium phosphate (anhydrous)": ["sodium hydrogen phosphate", "dibasic sodium phosphate"],
    "trisodium phosphate (anhydrous)": ["TSP", "tribasic sodium phosphate"],
    "monopotassium phosphate": ["potassium dihydrogen phosphate", "KH2PO4"],
    "sodium acetate (anhydrous)": ["NaAc"], "citric acid (anhydrous)": ["citric acid"],
}


def install(locker, store):
    """Add anything missing. Returns a list of names added."""
    added = []
    locker._defer = store._defer = True          # write the files once at the end, not after every record
    try:
        _install(locker, store, added)
    finally:
        locker._defer = store._defer = False
        if added:
            locker.save()
            store.save()
    return added


def _install(locker, store, added):
    for ion_id, z, lam, note in IONS:
        if ion_id not in store.data["ions"]:
            store.add_ion(ion_id, z, lam, SRC + (f"; {note}" if note else ""))
            added.append(ion_id)
    for name, formula, members, pkas, dhs in ACIDS:
        if name not in locker.data["acids"]:
            locker.add_acid(name, formula, members, pkas, SRC, dH_kJ=dhs)
            added.append(name)
    mo = locker.data["acids"]["molybdate"]
    if not mo.get("polymers"):
        locker.add_polymers("molybdate", "MoO4-2", MO_POLYMERS, SRC + "; Mo(VI) constants: see reference MoSpeciation")
        added.append("molybdate polymers")
    for name, spec in COMPOUNDS.items():
        if name in store.data["compounds"]:
            continue
        spec = dict(spec)
        store.add_compound(name, spec["formula"], spec["kind"], spec.get("acids", {}), spec.get("ions", {}), SRC,
                           assay=spec.get("assay", 1.0), note=spec.get("note", ""), density=spec.get("density"),
                           dH_soln_kJ=spec.get("dH"), acid_eq=spec.get("acid_eq", 0.0), base_eq=spec.get("base_eq", 0.0))
        if spec.get("aliases"):
            store.data["compounds"][name]["aliases"] = list(spec["aliases"])
        added.append(name)
    for name, al in ALIASES.items():
        rec = store.data["compounds"].get(name)
        if rec is not None and not rec.get("aliases"):
            rec["aliases"] = list(al)
            added.append(f"aliases for {name}")
