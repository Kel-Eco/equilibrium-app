"""Notes about a result. Each one appears only when it applies to what is in the beaker.

build(res, beaker) -> [{key, level, title, text, node}]; node is the equation (equations.py key) the note is about, or None.
Levels: 'warning' = the numbers may be noticeably off; 'info' = good to know.
"""
import redox
import saturation

ORDER = ["density", "ionic_strength", "conductivity", "lambda0", "gamma", "pka", "polymer", "charge_balance", "pH", "mixing", "binary",
         "sit_eps", "heat", "temperature"]


def _msg(key, level, title, text, node=None):
    return {"key": key, "level": level, "title": title, "text": text, "node": node}


def build(res, beaker):
    from checked_constants import unchecked_in
    from solver import CAPACITY_mL
    out = []
    add = lambda *a: out.append(_msg(*a))
    sp = {r["species"]: r["mol/kg water"] for r in res["species"]}
    I, T, vol = res["I"], res["T"], res["volume_mL"]
    seawater = bool(res.get("fill") and res["fill"]["S"] > 0)

    if vol > CAPACITY_mL:
        add("overflow", "warning", "The beaker would overflow", f"The volume is {vol:.0f} mL and the beaker holds {CAPACITY_mL:.0f} mL.", "density")
    elif vol > 0.8 * CAPACITY_mL:
        add("full", "info", "The beaker is over 80 % full", f"{vol:.0f} of {CAPACITY_mL:.0f} mL. Stirring may splash.", "density")

    # ---- activity model
    model = res["model"]
    pl = lambda ps: "; ".join(f"{c} with {a}" for c, a, _ in ps[:6]) + ("; and others" if len(ps) > 6 else "")
    if model == "Davies" and I > 0.5:
        add("davies", "warning", "Ionic strength is too high for Davies",
            f"Davies is not reliable above about 0.5 mol/kg, and this solution is at {I:.2g} mol/kg. Set the model to Automatic for a better estimate.", "gamma")
    if model == "Pitzer" and I > 6:
        add("pitzer_I", "warning", "Ionic strength is beyond the Pitzer range", f"Most constants were fitted up to 6 mol/kg or less; this solution is at {I:.2f} mol/kg.", "gamma")
    if model == "SIT" and I > 3.5:
        add("sit_I", "warning", "Ionic strength is high for SIT", f"SIT is most useful up to about 3.5 mol/kg; this solution is at {I:.2g} mol/kg.", "gamma")
    if model != "Davies" and res["gap"] > 0.03:
        k = {(c, a): kind for c, a, _, _, kind in res["calc"]["inter"]["pairs"]}
        borrowed = [p for p in res["gap_pairs"] if k.get(p[:2]) == "similar"]
        zero = [p for p in res["gap_pairs"] if k.get(p[:2]) == "none"]
        txt = [f"About {res['gap']:.0%} of the ion interactions here have no {model} constant in this app."]
        if borrowed:
            txt.append("A similar ion's value is used for " + pl(borrowed) + ".")
        if zero:
            txt.append("The specific interaction is left out for " + pl(zero) + ".")
        add("gap", "warning" if res["confidence"] in ("low", "unreliable") else "info", "Some ion constants are missing", " ".join(txt), "sit_eps" if model == "SIT" else "binary")
    if model == "Pitzer" and res["lone"] and res["gap"] <= 0.03:
        add("lone", "info", "One acid is treated approximately", "This app has no Pitzer constants for " + ", ".join(res["lone"]) +
            ". It is a small part of the solution, so its activity uses only the long-range part of the model. This affects the pH slightly.", "binary")
    if model != "Davies" and abs(T - 25) > 10:
        add("model_T", "info", "Interaction constants are for 25 \u00b0C",
            f"The solution is at {T:.1f} \u00b0C. The long-range part of the model is adjusted for temperature, but the constants for individual ions are not.", "gamma")
    fixed = [n for n in ("ascorbic acid", "formic acid", "molybdate") if beaker.acids.get(n, 0) > 0]
    if fixed and abs(T - 25) > 2:
        add("pk_T", "warning", "Some pKa values do not change with temperature",
            "This app has no temperature data for " + ", ".join(fixed) + ", so the values for 25 \u00b0C are used. The effect of temperature on pH may be wrong.", "pka")
    co2, nat = res.get("air"), (res.get("fill") or {}).get("co2")
    if co2:
        add("sw_air", "info", "Open to the air" if res["open_air"] else "Sealed: no CO\u2082 moves in or out",
            (f"Dissolved CO\u2082 is matched to air at {co2['ppm']:g} ppm after every change. A real beaker needs hours to days to get there. "
             "Evaporation and the loss of other gases are not modeled. " if res["open_air"] else
             f"The solution was last in equilibrium with air at {co2['ppm']:g} ppm CO\u2082 and {co2['T']:.1f} \u00b0C. The total carbon has not changed with the air since then. The air space under the lid and any change in pressure are ignored. ")
            + (f"The starting seawater had an alkalinity of {nat['alk'] * (1 - nat['S'] / 1000) * 1000:.2f} mmol per kg of seawater. "
               "Minor pairs such as MgF\u207a, which holds about a third of the fluoride in real seawater, are left out." if nat else ""), "air_co2")
    if seawater and not nat:
        add("sw_alk", "warning", "This seawater has no alkalinity",
            "The fill contains the major sea salts but no carbonate or borate, so it starts near pH 7 instead of about 8. Choose Natural seawater "
            "for a realistic pH.", "charge_balance")
    if seawater:
        if res["adds"]:
            add("sw_kappa", "info", "Conductivity is scaled to the seawater standard",
                f"The starting fill was matched to the PSS-78 salinity scale with a factor of {res['kappa_factor']:.3f}. The same factor is applied after "
                "additions, which is only approximate.", "conductivity")

    # ---- chemistry that is not modelled
    rx = redox.message(res)
    if rx:
        add("redox", rx[0], rx[1], rx[2], None)
    if res["calc"].get("systems") and any(s.get("polymers") for s in res["calc"]["systems"]) and beaker.acids.get("molybdate", 0) > 0:
        add("mo", "info", "Limits of the molybdate model",
            "Species with 1 and 7 Mo atoms are included; larger ones that form in concentrated acid are not. No "
            "activity model here has constants for ions with charges of 5\u2212 and 6\u2212, so treat the split between the forms as indicative. Reduction and the blue color reaction are not modeled.",
            "polymer")
    if sp.get("NH3", 0) > 1e-3:
        add("nh3", "info", "Ammonia can escape to the air", "Dissolved ammonia is volatile. A real open beaker would lose some, which lowers the pH over time. "
            "The app does not model that loss.", "mass_action")

    sat = res.get("saturation")
    if sat and sat["omega"]["calcite"] >= saturation.HIGH:
        add("omega", "warning", "A real solution could turn cloudy",
            f"Calcium carbonate is far above saturation (calcite \u03a9 = {sat['omega']['calcite']:.3g}). Solid CaCO\u2083 could form, which would lower the pH. "
            "The app keeps everything dissolved, so the pH and the Ca\u00b2\u207a and CO\u2083\u00b2\u207b values shown may be too high.", "saturation")

    # ---- temperature
    if res["heat_missing"]:
        add("heat_missing", "info", "Temperature change is incomplete",
            "No heat of solution is stored for " + ", ".join(dict.fromkeys(res["heat_missing"])) + ", so its own heating or cooling is left out.", "heat")
    unk = list(dict.fromkeys(k for a in res["adds"] for k in a["rxn"]["unknown"]))
    if unk:
        add("rxn_heat", "info", "Some reaction heat is left out",
            "No published heat of reaction is stored for " + ", ".join(unk) + ". The real temperature change may differ.", "heat")
    if res["adds"] and abs(res["dT_total"]) > 2:
        add("adiabatic", "info", "Temperature is an estimate",
            "It assumes no heat escapes from the beaker. A real beaker warms or cools less than this and then drifts back to room temperature.", "temperature")

    # ---- values not yet checked, by name
    un = unchecked_in(res, beaker)
    if un:
        n = len(un)
        add("unchecked", "info", f"{n} value{'s' if n > 1 else ''} not yet checked against a published table",
            ("These were" if n > 1 else "This was") + " entered from memory and may be slightly off:\n\n" + "\n".join(f"- {d}" for d, _ in un) +
            "\n\nThe other acid, conductivity and interaction values that matter here were compared with a published source. See **Where every constant comes from** at the "
            "bottom of the page.", un[0][1])

    rank = {k: i for i, k in enumerate(ORDER)}
    out.sort(key=lambda m: (m["level"] != "warning", rank.get(m["node"], 99)))
    return out
