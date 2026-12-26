"""Why the last temperature change moved each number, as a short table built from the two results.

Directions are read from the results themselves, so a row never claims a change that did not happen.
"""
import ph_scales
from pitzer import pKw

POPUP_MIN = 5.0            # degrees C; smaller changes are explained under "About these numbers" only
SUBTLE = 0.0005            # relative change treated as no change
OWN_ROWS = ("carbonic acid", "boric acid", "sulfuric acid (2nd step)")     # explained by their species, or too small to matter
LINKS = {
    "carbon": ("How temperature drives the seawater carbon system (Middelburg, Marine Carbon Biogeochemistry, chapter 5)",
               "https://link.springer.com/chapter/10.1007/978-3-030-10822-9_5"),
    "kappa": ("Why conductivity rises with temperature (USGS Water-Supply Paper 2311)", "https://pubs.usgs.gov/wsp/2311/report.pdf"),
    "water": ("Why the pH of pure water changes with temperature (LibreTexts)",
              "https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Supplemental_Modules_%28Physical_and_Theoretical_Chemistry%29/"
              "Acids_and_Bases/Acids_and_Bases_in_Aqueous_Solutions/The_pH_Scale/Temperature_Dependence_of_the_pH_of_pure_Water"),
}


def _amount(a, b):
    """Two amounts in mol/kg water as text, with a unit that suits them."""
    big = max(a, b)
    f, unit = (1e3, "mmol/kg water") if big >= 1e-3 else (1e6, "\u00b5mol/kg water")
    show = lambda v: f"{v * f:,.4g}" if v * f < 1000 else f"{v * f:,.0f}"
    return show(a), show(b), unit


def explain(was, now, scale):
    """{'title', 'rows': [(what, before, after, why)], 'links', 'notes'} for a change from result `was` to result `now`."""
    T0, T1 = was["T"], now["T"]
    hot = T1 > T0
    m0, m1 = ({s["species"]: s["mol/kg water"] for s in r["species"]} for r in (was, now))
    systems = {s["name"]: s for s in now["calc"]["systems"]}
    before = {s["name"]: s for s in was["calc"]["systems"]}
    weak = [n for n in systems if n != "sulfuric acid (2nd step)"]
    opened, carbon = now["open_air"], "carbonic acid" in systems
    more = "more" if hot else "less"
    rows = []

    # pH
    p0, p1 = was["ph_scales"][scale], now["ph_scales"][scale]
    kw0, kw1 = pKw(T0 + 273.15), pKw(T1 + 273.15)
    if abs(p1 - p0) < 0.01:
        why = ("Little change. CO\u2082 exchange with the air offsets the shift in the acids." if opened and carbon and len(weak) > 0 and now["ph_scales"][ph_scales.ACTIVITY] > 6.5
               else "Little change. Strong acids are already fully split, so there is no balance to shift." if not weak
               else "Little change. This app has no temperature data for the main acid here." if all(not any(systems[n]["dH"]) for n in weak if n != "ammonium")
               else "Little change. The acids here respond weakly to temperature.")
    elif abs(was["pH"] - kw0 / 2) < 0.02 and abs(now["pH"] - kw1 / 2) < 0.02:
        why = f"Water splits {more} into H\u207a and OH\u207b. It is still neutral, because the two stay equal."
    elif (p1 < p0) == hot:
        why = (f"Water splits {more}, and OH\u207b is nearly fixed here, so H\u207a {'rises' if hot else 'falls'}." if not weak or now["pH"] > kw1 - 3
               else f"Weak acids and water give up H\u207a {more} easily when {'warm' if hot else 'cold'}.")
        if opened and carbon:
            why += " Exchange of CO\u2082 with the air also moves it."
    else:
        why = ("CO\u2082 exchange with the air outweighs the shift in the acids." if opened and carbon else
               f"The main acid here holds H\u207a {'more' if hot else 'less'} tightly when {'warm' if hot else 'cold'}, unlike most weak acids.")
    rows.append((ph_scales.LABEL[scale], f"{p0:.2f}" if abs(p1 - p0) >= 0.01 else f"{p0:.3f}", f"{p1:.2f}" if abs(p1 - p0) >= 0.01 else f"{p1:.3f}", why))
    rows.append(("Neutral pH", f"{kw0 / 2:.2f}", f"{kw1 / 2:.2f}", f"Splitting water takes in heat, so {'warming favors it' if hot else 'cooling works against it'}."))

    def amount(label, ids, up, down):
        a, b = sum(m0.get(i, 0) for i in ids), sum(m1.get(i, 0) for i in ids)
        if max(a, b) < 1e-9:
            return
        x, y, unit = _amount(a, b)
        rows.append((f"{label} ({unit})", x, y, "Almost no change." if x == y or abs(b - a) < SUBTLE * max(a, b) else up if b > a else down))

    if carbon:
        air_up, air_down = "Cold water holds more CO\u2082, so some came in from the air.", "Warm water holds less CO\u2082, so some left to the air."
        amount("CO\u2082*", ["H2CO3"], air_up if opened else "Some HCO\u2083\u207b took up H\u207a.", air_down if opened else "Some gave up H\u207a and became HCO\u2083\u207b.")
        d = {k: sum(m1.get(i, 0) for i in ids) - sum(m0.get(i, 0) for i in ids) for k, ids in (("CO\u2082*", ["H2CO3"]), ("CO\u2083\u00b2\u207b", ["CO3-2", "MgCO3", "CaCO3"]))}
        gain, lose = (" and ".join(k for k in d if (d[k] > 0) == up) for up in (True, False))
        amount("HCO\u2083\u207b", ["HCO3-"], "Gained from the CO\u2082 taken in." if opened else f"Some {lose} turned into it.",
               "Lost along with the CO\u2082 that left." if opened else f"Some became {gain}.")
        amount("CO\u2083\u00b2\u207b, total", ["CO3-2", "MgCO3", "CaCO3"], "Some HCO\u2083\u207b gave up H\u207a.", "Some took up H\u207a and became HCO\u2083\u207b.")
        if any(m1.get(i, 0) > 1e-9 for i in ("MgCO3", "CaCO3")):
            amount("Mg and Ca carbonate pairs", ["MgCO3", "CaCO3"], ("More CO\u2083\u00b2\u207b is available, and warm" if opened else "Warm") + " water shields charges less, so opposite ions pair up more." if hot else "More CO\u2083\u00b2\u207b is available to pair.",
                   "Cold water shields charges better, so fewer opposite ions pair up." if not hot else "Less CO\u2083\u00b2\u207b is available to pair.")
        if not opened:
            import air_co2
            S = lambda r: min(40.0, 1000 * r["calc"]["frac"])
            pc = [r_m.get("H2CO3", 0) * (1 - r["calc"]["frac"]) / air_co2.K0(r["T"], S(r)) * 1e6 for r, r_m in ((was, m0), (now, m1))]
            num = lambda v: f"{v:,.0f}" if v >= 100 else f"{v:.3g}"
            rows.append(("CO\u2082 pressure (\u00b5atm)", num(pc[0]), num(pc[1]), f"{'Warm' if hot else 'Cold'} water holds dissolved gas {'less' if hot else 'more'} easily."))
        if was.get("saturation") and now.get("saturation"):
            a, b = (r["saturation"]["omega"]["calcite"] for r in (was, now))
            rows.append(("Calcite saturation (\u03a9)", f"{a:.3g}", f"{b:.3g}", ("CaCO\u2083 is less soluble in warm water" if hot else "CaCO\u2083 is more soluble in cold water")
                         + ((", and there is " + ("more" if hot else "less") + " CO\u2083\u00b2\u207b.") if (d["CO\u2083\u00b2\u207b"] > 0) == hot else ".") if (b > a) == hot
                         else "The change in CO\u2083\u00b2\u207b outweighs the change in solubility."))
    if "ammonium" in systems:
        amount("NH\u2083", ["NH3"], "NH\u2084\u207a gives up H\u207a much more easily when warm." if hot else "More NH\u2084\u207a gave up H\u207a.",
               "NH\u2084\u207a holds its H\u207a much more tightly when cold." if not hot else "Some took up H\u207a and became NH\u2084\u207a.")
    if "boric acid" in systems:
        amount("B(OH)\u2084\u207b", ["H2BO3-"], "Some B(OH)\u2083 turned into it.", "Some took up H\u207a and became B(OH)\u2083.")
    for n, s in systems.items():
        if n in OWN_ROWS or n not in before or (n == "hydrofluoric acid" and s["total"] < 1e-4):
            continue
        i = min(range(len(s["pK_T"])), key=lambda k: abs(s["pK_T"][k] - now["pH"]))
        a, b, dH = before[n]["pK_T"][i], s["pK_T"][i], s["dH"][i]
        label = f"pKa of {n}" + (f", step {i + 1}" if len(s["pK_T"]) > 1 else "")
        rows.append((label, f"{a:.2f}", f"{b:.2f}", "This app has no temperature data for it, so the 25 \u00b0C value is kept." if not dH else
                     "Hardly moves: giving up H\u207a takes almost no heat." if abs(b - a) < 0.02 else
                     f"Giving up H\u207a {'takes in' if dH > 0 else 'releases'} heat, so {'warming' if hot else 'cooling'} {'favors' if (dH > 0) == hot else 'works against'} it."))

    # conductivity
    k0, k1 = was["kappa_mScm"], now["kappa_mScm"]
    f, unit = (1, "mS/cm") if max(k0, k1) >= 0.01 else (1000, "\u00b5S/cm")
    rate = (k1 / k0 - 1) / (T1 - T0) * 100 if k0 > 0 and T1 != T0 else 0
    fast = f"{'Warm' if hot else 'Cold'} water is {'less' if hot else 'more'} viscous, so ions move {'faster' if hot else 'more slowly'}"
    rows.append((f"Conductivity ({unit})", f"{k0 * f:.4g}", f"{k1 * f:.4g}",
                 fast + ((f": about {rate:.1f}% per \u00b0C." if (now.get("fill") or {}).get("S", 0) > 0 else ". The app uses 2% per \u00b0C here.") if (k1 > k0) == hot and rate < 4 else f". The number of ions also changed.")))
    notes = []
    if was["model"] != now["model"]:
        notes.append(f"The app also changed from the {was['model']} to the {now['model']} model, which accounts for part of these changes.")
    if not opened and carbon:
        notes.append("The air space under the lid and the small rise in pressure are ignored.")
    return {"title": f"What {'heating' if hot else 'cooling'} did: {T0:.4g} \u2192 {T1:.4g} \u00b0C", "head": (f"{T0:.4g} \u00b0C", f"{T1:.4g} \u00b0C"), "rows": rows, "notes": notes,
            "links": ([LINKS["carbon"]] if carbon else []) + [LINKS["water"], LINKS["kappa"]]}


def markdown(x):
    esc = lambda t: t.replace("*", "\\*").replace("|", "\\|").replace("~", "\\~")
    out = [f"| What changed | {x['head'][0]} | {x['head'][1]} | Why |", "| --- | --- | --- | --- |"]
    out += ["| " + " | ".join(esc(c) for c in row) + " |" for row in x["rows"]]
    out += [""] + [n + "\n" for n in x["notes"]]
    out += ["**Learn more**", ""] + [f"- [{name}]({url})" for name, url in x["links"]]
    return "\n".join(out)
