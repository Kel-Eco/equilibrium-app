"""Safety notes shown after each addition.

These are rough guides from a simple model. The pH cut-offs follow the usual regulatory rule of thumb that a solution at
pH <= 2 or >= 11.5 is treated as likely to cause serious eye damage (GHS/CLP-style classification by pH); that figure and
the chemical notes below were written from memory and are NOT a substitute for the safety data sheet (SDS) or your
laboratory's own rules. Users can add their own note to any compound in the locker (the "hazard" field).
"""
LEVELS = {"info": 1, "caution": 2, "danger": 3}

DISCLAIMER = ("This is only a model, and these notes are rough guides. Always check the safety data sheet (SDS) for every "
              "chemical and follow your laboratory's rules before preparing a solution for real.")

PH_DANGER_LOW, PH_DANGER_HIGH = 2.0, 11.5
PH_CAUTION_LOW, PH_CAUTION_HIGH = 3.0, 10.5
RISE_CAUTION_K = 10.0          # temperature rise from this addition (or in total) that earns a caution
HOT_DANGER_C = 50.0            # skin-burn range
HOT_BOILING_C = 80.0
EXOTHERMIC_INFO_K = 2.0

# (substring of the lower-case compound name) -> (level, note)
HAZARDS = {
    "hydrofluoric": ("danger", "Hydrofluoric acid is highly toxic and penetrates skin, causing severe, delayed burns. It needs "
                               "HF-specific training, PPE and calcium gluconate gel on hand. Never use glass containers."),
    "perchloric": ("danger", "Perchloric acid is a strong oxidiser. Hot or concentrated perchloric acid can form explosive mixtures "
                             "with organic material. Use a perchloric-rated fume hood."),
    "sulfuric acid (98": ("caution", "Concentrated sulfuric acid causes severe burns and heats strongly on dilution. Add acid slowly "
                                    "to water, never water to acid, with stirring and cooling."),
    "nitric acid": ("caution", "Nitric acid is a corrosive oxidiser; concentrated acid gives toxic nitrogen-oxide fumes. Use a fume hood."),
    "hydrochloric acid": ("caution", "Concentrated hydrochloric acid gives corrosive fumes. Use a fume hood."),
    "hydrobromic acid": ("caution", "Hydrobromic acid is corrosive and gives corrosive fumes. Use a fume hood."),
    "phosphoric acid": ("caution", "Concentrated phosphoric acid is corrosive."),
    "acetic acid (glacial)": ("caution", "Glacial acetic acid is corrosive and flammable, with irritating vapour. Use a fume hood."),
    "ammonia solution": ("caution", "Concentrated ammonia solution is corrosive with irritating vapour. Use a fume hood. Ammonia "
                                    "loss to the air is not modelled."),
    "sodium hydroxide": ("caution", "Strong bases cause serious eye damage and skin burns, and heat strongly when dissolved."),
    "potassium hydroxide": ("caution", "Strong bases cause serious eye damage and skin burns, and heat strongly when dissolved."),
    "lithium hydroxide": ("caution", "Strong bases cause serious eye damage and skin burns, and heat when dissolved."),
    "oxalic acid": ("caution", "Oxalic acid is toxic if swallowed and harmful in contact with skin."),
    "antimon": ("caution", "Antimony compounds are toxic. Avoid dust, wash hands, and dispose of waste as hazardous chemical waste."),
    "molybdate": ("info", "Molybdate and heptamolybdate reagents may be harmful; check the SDS and dispose of waste as chemical waste."),
    "sodium fluoride": ("caution", "Fluoride salts are toxic if swallowed; acidifying them can release hydrofluoric acid."),
    "ammonium fluoride": ("caution", "Fluoride salts are toxic if swallowed; acidifying them can release hydrofluoric acid."),
    "boric acid": ("info", "Boric acid is suspected of damaging fertility or the unborn child in some classifications; check the SDS."),
}


def _item(key, level, title, text):
    return {"key": key, "level": level, "title": title, "text": text}


def assess(res, beaker, store=None):
    """res: result dict from Beaker.result(). Returns {'level': str|None, 'items': [...], 'disclaimer': str}."""
    items = []
    pH = res["pH"]
    ppe = "Wear splash goggles (or a face shield), chemical-resistant gloves and a lab coat if you prepare this solution in a laboratory."
    if pH <= PH_DANGER_LOW:
        items.append(_item("ph_low", "danger", f"Corrosive acid, pH {pH:.2f}",
                           f"At this pH the solution is likely to cause serious eye damage and skin burns. {ppe}"))
    elif pH <= PH_CAUTION_LOW:
        items.append(_item("ph_low_c", "caution", f"Acidic, pH {pH:.2f}",
                           f"Irritating to eyes and skin. {ppe}"))
    elif pH >= PH_DANGER_HIGH:
        items.append(_item("ph_high", "danger", f"Corrosive base, pH {pH:.2f}",
                           f"At this pH the solution is likely to cause serious eye damage and skin burns. {ppe}"))
    elif pH >= PH_CAUTION_HIGH:
        items.append(_item("ph_high_c", "caution", f"Alkaline, pH {pH:.2f}",
                           f"Irritating to eyes and skin. {ppe}"))

    adds = res.get("adds") or []
    last = adds[-1] if adds else None
    T, dT_total = res["T"], res["dT_total"]
    if T >= HOT_DANGER_C:
        extra = " The solution would be close to boiling and could spit." if T >= HOT_BOILING_C else ""
        items.append(_item("hot", "danger", f"Hot: {T:.1f} °C",
                           f"Burn and scald risk. Let the solution cool, use heat-resistant gloves, and add reagents more slowly.{extra}"))
    elif dT_total >= RISE_CAUTION_K or (last and last["dT"] >= RISE_CAUTION_K):
        items.append(_item("rise", "caution", f"Strong heating: +{max(dT_total, last['dT'] if last else 0):.1f} K",
                           "The solution gets noticeably hot. Add slowly, stir, and cool in a water bath if you try this for real."))
    if last and last["dT"] >= EXOTHERMIC_INFO_K:
        parts = []
        if last["dH"]:
            parts.append(f"heat of solution/dilution ({last['dH'] * last['mol']:.1f} kJ)")
        if last["cancel"] > 0:
            parts.append(f"neutralisation of {last['cancel']:.3g} mol acid with base ({-55.8 * last['cancel']:.1f} kJ)")
        what = " and ".join(parts) or "the reaction"
        items.append(_item("exo", "caution" if last["dT"] >= RISE_CAUTION_K else "info",
                           f"Exothermic addition: +{last['dT']:.1f} K",
                           f"This addition releases heat from {what}. The model gives the bulk temperature; the spot where the "
                           "chemical lands is hotter and can spatter. Add acids to water slowly, never water to acid."))

    op = beaker.recipe[-1] if beaker.recipe else None
    if op and op["mode"] != "solution" and store is not None:
        c = store.get(op["compound"])
        conc = (op["mode"] == "vol" and op.get("molarity") is None) or (op["mode"] == "mass" and c.get("density"))
        if conc:
            items.append(_item("conc", "caution", "Concentrated reagent added as supplied",
                               "The concentrated reagent is far more hazardous than the diluted solution: fumes, splashing and "
                               "heat. Handle it in a fume hood with full PPE."))

    seen = set()
    for name in sorted(beaker.components):
        low = name.lower()
        notes = []
        for sub, (lvl, text) in HAZARDS.items():
            if sub in low and text not in seen:
                notes.append((lvl, text))
        custom = (store.get(name).get("hazard") if (store is not None and name in store.data["compounds"]) else None)
        if custom:
            notes.append(("caution", custom))
        for lvl, text in notes:
            seen.add(text)
            items.append(_item(f"hazard:{name}:{text[:12]}", lvl, name, text))

    items.sort(key=lambda i: -LEVELS[i["level"]])
    top = max((LEVELS[i["level"]] for i in items), default=0)
    level = {3: "danger", 2: "caution", 1: "info", 0: None}[top]
    return {"level": level, "items": items, "disclaimer": DISCLAIMER}


def danger_keys(a):
    return {i["key"] for i in a["items"] if i["level"] == "danger"}
