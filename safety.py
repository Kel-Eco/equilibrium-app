"""Hazards of preparing the solution in the beaker, and the protective equipment (PPE) they call for.

These are rough guides from a simple model. The pH cut-offs follow the usual regulatory rule of thumb that a solution at
pH <= 2 or >= 11.5 is treated as likely to cause serious eye damage (GHS/CLP-style classification by pH); that figure and
the chemical notes below were written from memory and are NOT a substitute for the safety data sheet (SDS). Users can add their own note to any compound in the locker (the "hazard" field).
"""
import redox

LEVELS = {"info": 1, "caution": 2, "danger": 3}

DISCLAIMER = ("These are rough guides from a simple model. Before preparing any solution, read the safety data sheet (SDS) for every chemical.")

PH_DANGER_LOW, PH_DANGER_HIGH = 2.0, 11.5
PH_CAUTION_LOW, PH_CAUTION_HIGH = 3.0, 10.5
RISE_CAUTION_K = 10.0          # temperature rise from this addition (or in total) that earns a caution
HOT_DANGER_C = 50.0            # skin-burn range
HOT_BOILING_C = 80.0

HAZARDS = {
    # name fragment: (level, protective equipment beyond goggles + gloves + coat, note)
    "hydrofluoric": ("danger", ("shield", "hood"), "Highly toxic. It penetrates skin and causes severe, delayed burns. It needs HF-specific training, "
                     "and calcium gluconate gel within reach. Never use glass containers."),
    "perchloric": ("danger", ("shield", "hood"), "Strong oxidizer. Hot or concentrated perchloric acid can form explosive mixtures with organic material. "
                   "Use a hood rated for perchloric acid."),
    "sulfuric acid (98": ("danger", ("shield",), "Causes severe burns and heats strongly on dilution. Add acid slowly to water, never water to acid, with "
                          "stirring and cooling."),
    "nitric acid": ("danger", ("shield", "hood"), "Corrosive oxidizer. The concentrated acid gives off toxic nitrogen oxide fumes."),
    "hydrochloric acid": ("danger", ("shield", "hood"), "Corrosive, with choking fumes from the concentrated acid."),
    "hydrobromic acid": ("danger", ("shield", "hood"), "Corrosive, with corrosive fumes."),
    "phosphoric acid": ("caution", (), "The concentrated acid is corrosive to skin and eyes."),
    "acetic acid (glacial)": ("danger", ("shield", "hood"), "Corrosive and flammable, with irritating vapor. Keep away from flames."),
    "formic acid": ("danger", ("shield", "hood"), "Corrosive and flammable, with irritating vapor. It causes burns quickly on skin."),
    "ammonia solution": ("danger", ("shield", "hood"), "Corrosive, with a strongly irritating vapor. Never mix with bleach."),
    "sodium hydroxide": ("danger", ("shield",), "Causes serious eye damage and skin burns, and heats strongly as it dissolves. Add it slowly to cool water."),
    "potassium hydroxide": ("danger", ("shield",), "Causes serious eye damage and skin burns, and heats strongly as it dissolves. Add it slowly to cool water."),
    "lithium hydroxide": ("danger", ("shield",), "Causes serious eye damage and skin burns, and heats as it dissolves. The dust is harmful."),
    "oxalic acid": ("caution", (), "Toxic if swallowed, harmful through the skin, and damaging to eyes."),
    "antimon": ("caution", (), "Antimony compounds are toxic. Avoid raising dust, wash hands afterward, and collect the waste as hazardous."),
    "molybdate": ("info", (), "May irritate eyes and airways. Avoid dust and collect the waste for proper disposal."),
    "sodium fluoride": ("caution", (), "Toxic if swallowed. Acid turns fluoride into hydrofluoric acid, so do not acidify it."),
    "ammonium fluoride": ("caution", (), "Toxic if swallowed or absorbed. Acid turns fluoride into hydrofluoric acid, so do not acidify it."),
    "sodium perchlorate": ("caution", (), "Oxidizer. Keep it away from organic and combustible material."),
    "ammonium nitrate": ("caution", (), "Oxidizer. Keep it away from heat, fuels and combustible material."),
    "potassium nitrate": ("info", (), "Oxidizer. Keep it away from combustible material."),
    "sodium nitrate": ("info", (), "Oxidizer. Keep it away from combustible material."),
    "boric acid": ("caution", (), "Suspected of harming fertility and the unborn child. Avoid breathing the dust."),
    "lithium chloride": ("info", (), "Harmful if swallowed."),
    "sodium carbonate": ("info", (), "Irritates eyes."),
    "trisodium phosphate": ("caution", (), "Strongly alkaline in water; irritates skin and damages eyes."),
    "tripotassium phosphate": ("caution", (), "Strongly alkaline in water; irritates skin and damages eyes."),
    "calcium chloride": ("info", (), "Irritates eyes, and warms as it dissolves."),
}
# items: goggles, shield, gloves, coat, hood, heat
PPE = {
    "goggles": ("Splash goggles", "Protect the eyes from splashes. Ordinary glasses are not enough."),
    "shield": ("Face shield", "Worn over goggles when a splash could burn the face."),
    "gloves": ("Chemical gloves", "Check that the glove material resists the chemicals you are using."),
    "coat": ("Lab coat", "Keep it buttoned, with long trousers and closed shoes."),
    "hood": ("Fume hood", "Work in a fume hood so vapor and fumes are drawn away."),
    "heat": ("Heatproof gloves", "For handling the hot beaker."),
}
BASE = ("goggles", "gloves", "coat")


def chemical_hazards(name, store=None):
    """Hazard notes for one chemical as supplied: [(level, extra ppe, text)]."""
    low = name.lower()
    out = [v for sub, v in HAZARDS.items() if sub in low]
    custom = store.data["compounds"].get(name, {}).get("hazard") if store is not None else None
    if custom:
        out.append(("caution", (), custom))
    return out


def _item(key, level, title, text, ppe=()):
    return {"key": key, "level": level, "title": title, "text": text, "ppe": tuple(dict.fromkeys((BASE if level != "info" else ()) + tuple(ppe)))}


def assess(res, beaker, store=None):
    """Hazards of preparing this solution (reagents, mixing, result).
    Returns {'level', 'items': [...], 'ppe': [{id, name, about, level, why: [item titles + texts]}], 'disclaimer'}."""
    items = []
    pH = res["pH"]
    burn = "Likely to cause serious eye damage and skin burns. Rinse any splash with plenty of water at once."
    if pH <= PH_DANGER_LOW:
        items.append(_item("ph_low", "danger", f"Corrosive acid, pH {pH:.2f}", burn, ("shield",)))
    elif pH <= PH_CAUTION_LOW:
        items.append(_item("ph_low_c", "caution", f"Acidic, pH {pH:.2f}", "Irritating to eyes and skin."))
    elif pH >= PH_DANGER_HIGH:
        items.append(_item("ph_high", "danger", f"Corrosive base, pH {pH:.2f}", burn, ("shield",)))
    elif pH >= PH_CAUTION_HIGH:
        items.append(_item("ph_high_c", "caution", f"Alkaline, pH {pH:.2f}", "Irritating to eyes and skin."))

    hf = next((r["mol/kg water"] for r in res["species"] if r["species"] == "HF"), 0.0)
    if hf > 1e-3 and not any("hydrofluoric" in n.lower() for n in beaker.components):
        items.append(_item("hf_forms", "danger", "Hydrofluoric acid has formed",
                           f"Fluoride in this acidic mixture has turned into about {hf:.2g} mol/kg of hydrofluoric acid, which is highly toxic and causes "
                           "severe, delayed burns. Do not prepare this without HF training.", ("shield", "hood")))

    adds = res.get("adds") or []
    peak = max([res["T"]] + [a["T_after"] for a in adds])
    if peak >= HOT_DANGER_C:
        extra = " Near boiling, it can spit." if peak >= HOT_BOILING_C else ""
        items.append(_item("hot", "danger", f"Hot: about {peak:.0f} \u00b0C while mixing",
                           f"Burn and scald risk. Add reagents slowly, stir, cool in a water bath, and let it cool before handling.{extra}", ("shield", "heat")))
    else:
        top = max((a for a in adds), key=lambda a: a["dT"], default=None)
        if top and max(top["dT"], res["dT_total"]) >= RISE_CAUTION_K:
            items.append(_item("rise", "caution", f"Strong heating: up {max(top['dT'], res['dT_total']):.0f} \u00b0C",
                               "The bulk of the solution gets noticeably warm, and the spot where the chemical lands is hotter and can spatter. Add slowly "
                               "and stir. Add acids to water, never water to acid.", ("heat",)))

    for key, lvl, title, text, ppe in redox.hazards(res):
        items.append(_item(key, lvl, title, text, ppe))

    for name in sorted(beaker.components):
        for lvl, ppe, text in chemical_hazards(name, store):
            items.append(_item(f"hazard:{name}:{text[:12]}", lvl, name[0].upper() + name[1:], text, ppe))

    items.sort(key=lambda i: -LEVELS[i["level"]])
    top = max((LEVELS[i["level"]] for i in items), default=0)
    level = {3: "danger", 2: "caution", 1: "info", 0: None}[top]
    ppe = []
    for pid, (nm, about) in PPE.items():
        why = [i for i in items if pid in i["ppe"]]
        if why:
            ppe.append({"id": pid, "name": nm, "about": about, "level": why[0]["level"], "why": why})
    return {"level": level, "items": items, "ppe": ppe, "disclaimer": DISCLAIMER}


def heat_note(T0, T1, kind):
    """Caution shown before an addition that heats strongly: {level, title, lines}, or None. kind: the chemical's kind, or 'solution'."""
    rise = T1 - T0
    if rise < RISE_CAUTION_K and not (T1 >= HOT_DANGER_C and rise >= 2):
        return None
    how = {"acid": "Add the acid to the water slowly, in small portions, with stirring. Never pour water into the acid.",
           "base": "Add the base to the water slowly, in small portions, with stirring. Never pour water onto the base."}.get(
               kind, "Add it slowly, in small portions, with stirring.")
    lines = [how, "Let the beaker cool between portions, or stand it in an ice bath.",
             "The estimate is for the whole beaker. The spot where the chemical lands gets much hotter and can spatter."]
    if T1 >= HOT_BOILING_C:
        lines.insert(0, "The mixture could boil and spit hot, corrosive liquid. The app does not model boiling, so its results would not be reliable here."
                     if T1 >= 95 else "This is close to boiling, and the mixture can spit hot liquid.")
    return {"level": "danger" if T1 >= HOT_DANGER_C else "caution", "lines": lines,
            "title": f"Strongly exothermic: from {T0:.0f} to about {T1:.0f} \u00b0C if added all at once"}
