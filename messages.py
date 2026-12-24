"""Notes about a result. Each one appears only when it applies to what is in the beaker.

build(res, beaker) -> [{key, level, title, text, node}]; node is the equation (equations.py key) the note is about, or None.
Levels: 'warning' = the numbers may be noticeably off; 'info' = good to know.
"""
from collections import OrderedDict

ORDER = ["density", "ionic_strength", "conductivity", "lambda0", "gamma", "pka", "polymer", "charge_balance", "pH", "mixing", "binary",
         "heat", "temperature"]
SULF = "sulfuric acid (2nd step)"


def _msg(key, level, title, text, node=None):
    return {"key": key, "level": level, "title": title, "text": text, "node": node}


def build(res, beaker):
    from checked_constants import unchecked_in
    from solver import CAPACITY_mL
    out = []
    add = lambda *a: out.append(_msg(*a))
    sp = {r["species"]: r["mol/kg water"] for r in res["species"]}
    I, T, vol, pitzer = res["I"], res["T"], res["volume_mL"], res["model"] == "Pitzer"
    sulfate = beaker.acids.get(SULF, 0) > 0
    seawater = bool(res.get("fill") and res["fill"]["S"] > 0)

    if vol > CAPACITY_mL:
        add("overflow", "warning", "The beaker would overflow", f"The volume is {vol:.0f} mL and the beaker holds {CAPACITY_mL:.0f} mL.", "density")
    elif vol > 0.8 * CAPACITY_mL:
        add("full", "info", "The beaker is over 80 % full", f"{vol:.0f} of {CAPACITY_mL:.0f} mL. Stirring may splash.", "density")

    # ---- activity model
    if not pitzer and I > 0.5:
        add("davies", "warning", "Ionic strength is high for this model",
            f"The Davies equation is not reliable above about 0.5 mol/kg, and this solution is at {I:.2g} mol/kg. Activity coefficients, and so pH "
            "and the acid-base species, are rough estimates.", "gamma")
    if res.get("pitzer_T"):
        add("pitzer_T", "info", "Simpler activity model used because of temperature",
            f"The Pitzer model would suit this mixture, but its values apply at 20\u201330 \u00b0C and the solution is at {T:.1f} \u00b0C. "
            "Davies is used instead.", "gamma")
    if res.get("pitzer_error"):
        add("pitzer_err", "warning", "Pitzer model did not solve", f"Davies is used instead ({res['pitzer_error']}).", "gamma")
    if pitzer and I > 6:
        add("pitzer_I", "warning", "Ionic strength is beyond the Pitzer range", f"The values were fitted up to 6 mol/kg; this solution is at {I:.2f} mol/kg.", "gamma")
    if pitzer and sulfate and sp.get("H+", 0) > 1e-3:
        add("h2so4", "warning", "Sulfuric acid activity is a little low",
            "Between 0.1 and 1 mol/kg, this model's activity coefficient for sulfuric acid comes out about 6 to 8 % below handbook values. "
            "That shifts pH by roughly 0.03.", "gamma")
    if pitzer:
        gone = [ids for kind, *ids in res.get("pitzer_missing", []) if all(sp.get(i, 0) > 1e-4 for i in ids)]
        if gone:
            add("psi", "info", "Some ion-interaction terms are taken as zero",
                "No value is stored for these combinations: " + "; ".join(", ".join(g) for g in gone) + ". Their effect is usually small.", "mixing")
    if seawater:
        add("sw_alk", "warning", "This seawater has no alkalinity",
            "The fill contains the major sea salts but no carbonate or borate, so it starts near pH 7 instead of about 8. Add sodium bicarbonate "
            "to represent alkalinity.", "charge_balance")
        if res["adds"]:
            add("sw_kappa", "info", "Conductivity is scaled to the seawater standard",
                f"The starting fill was matched to the PSS-78 salinity scale with a factor of {res['kappa_factor']:.3f}. The same factor is applied after "
                "additions, which is only approximate.", "conductivity")

    # ---- chemistry that is not modelled
    if res["calc"].get("systems") and any(s.get("polymers") for s in res["calc"]["systems"]) and beaker.acids.get("molybdate", 0) > 0:
        add("mo", "info", "Limits of the molybdate model",
            "Species with 1 and 7 Mo atoms are included; larger ones that form in concentrated acid are not. The activity model is weak for ions with "
            "charges of 5\u2212 and 6\u2212, so treat the split between the forms as indicative. Reduction and the blue color reaction are not modeled.",
            "polymer")
    if sp.get("NH3", 0) > 1e-3:
        add("nh3", "info", "Ammonia can escape to the air", "Dissolved ammonia is volatile. A real open beaker would lose some, which lowers the pH over time. "
            "The app does not model that loss.", "mass_action")

    # ---- temperature
    if res["heat_missing"]:
        add("heat_missing", "info", "Temperature change is incomplete",
            "No heat of solution is stored for " + ", ".join(dict.fromkeys(res["heat_missing"])) + ", so its own heating or cooling is left out.", "heat")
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
