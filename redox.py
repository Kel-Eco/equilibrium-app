"""Redox reactions are not calculated. This lists the ones a mixture could undergo, how fast to expect them, and the hazards of
an oxidizer mixed with organic material. A later redox model can replace the notes pair by pair.

Speeds are general chemical knowledge for room temperature, not calculated: perchlorate is slow to react in dilute solution although it is a strong
oxidizer on paper; molybdate is reduced by ascorbic acid in the molybdenum blue method, quickly with phosphate and antimony present.
"""
TRACE = 1e-6               # mol per kg of water; less than this is ignored
STRONG_NITRIC = 2.0        # mol/kg nitrate with pH below 0.5: treated as strong nitric acid
QUICK, SLOW, HARDLY = "quickly", "slowly", "hardly at all"

OXIDIZERS = {"ClO4-": "perchlorate", "NO3-": "nitrate", "molybdate": "molybdate, Mo(VI)"}
REDUCERS = {"ascorbic acid": "ascorbic acid", "I-": "iodide", "oxalic acid": "oxalate", "formic acid": "formate"}
ORGANICS = {"ascorbic acid": "ascorbic acid", "oxalic acid": "oxalic acid", "formic acid": "formic acid or formate", "acetic acid": "acetic acid or acetate",
            "citric acid": "citric acid or citrate", "tartaric acid": "tartaric acid", "phthalic acid": "phthalate", "tris": "tris", "SbOTart-": "antimonyl tartrate"}


def _strong_nitric(res):
    return res["totals"].get("NO3-", 0) >= STRONG_NITRIC and res["pH"] < 0.5


def pairs(res):
    """[(oxidizer, reducing agent, speed, what to expect)] for the solution, fastest first."""
    t, pH, out = res["totals"], res["pH"], []
    has = lambda k: t.get(k, 0) > TRACE
    for red, name in REDUCERS.items():
        if not has(red):
            continue
        if has("ClO4-"):
            out.append(("perchlorate", name, HARDLY, "Perchlorate is a strong oxidizer on paper, but it reacts extremely slowly in dilute solution at room temperature."))
        if has("NO3-"):
            if _strong_nitric(res):
                out.append(("strong nitric acid", name, QUICK, "Strong nitric acid can oxidize it and give off toxic nitrogen oxides, faster when hot."))
            else:
                out.append(("nitrate", name, HARDLY, "Nitrate reacts very slowly unless the solution is strongly acidic and concentrated."))
        if has("molybdate") and red == "ascorbic acid":
            if pH < 3 and has("phosphoric acid"):
                out.append(("molybdate", name, QUICK, "This is the molybdenum blue reaction. The solution turns blue" + (", within minutes with the antimony present." if has("SbOTart-") else ". Without antimony it is much slower unless heated.")))
            else:
                out.append(("molybdate", name, SLOW, "Some Mo(VI) is reduced over hours to days, and the solution can turn blue." + (" Adding phosphate would make this much faster." if pH < 3 else " It is faster in acid.")))
        if has("molybdate") and red == "I-" and pH < 2:
            out.append(("molybdate", name, SLOW, "In acid, some iodide can turn into yellow-brown iodine."))
        if res.get("open_air") and red == "ascorbic acid":
            out.append(("oxygen from the air", name, SLOW, "Ascorbic acid breaks down over hours to days, faster at high pH and with traces of copper or iron."))
        if res.get("open_air") and red == "I-" and pH < 4:
            out.append(("oxygen from the air", name, SLOW, "In acid, iodide slowly turns into yellow-brown iodine."))
    order = {QUICK: 0, SLOW: 1, HARDLY: 2}
    return sorted(out, key=lambda p: order[p[2]])


def message(res):
    """(level, title, text) for the notes list, or None."""
    p = pairs(res)
    if not p:
        return None
    quick = p[0][2] == QUICK
    title = "A redox reaction would change this solution" if quick else "Redox reactions are not calculated"
    text = ("The app never moves electrons between chemicals, so every substance keeps its oxidation state. In a real beaker:\n\n"
            + "\n".join(f"- **{o[0].upper() + o[1:]} with {r}: {s}.** {t}" for o, r, s, t in p)
            + ("\n\nThe pH and species shown are for the mixture before that reaction." if quick else "")
            + "\n\nThe confidence label covers only the pH and ion calculations. These speeds are general guidance, not calculated.")
    return ("warning" if quick else "info"), title, text


def hazards(res):
    """[(key, level, title, text, extra ppe)] for an oxidizer mixed with organic or other fuel-like material."""
    t, out = res["totals"], []
    org = [n for k, n in ORGANICS.items() if t.get(k, 0) > TRACE]
    names = org[0] if len(org) == 1 else ", ".join(org[:-1]) + " and " + org[-1] if org else ""
    if t.get("ClO4-", 0) > TRACE and org:
        out.append(("ox_perchlorate", "danger", "Perchlorate mixed with organic material",
                    f"This contains perchlorate and {names}. It is stable as a dilute solution, but the dried residue can burn or explode. Never mix them as dry solids, "
                    "and do not let the solution dry out, on the bench, in a filter or on a hot plate. Rinse spills with plenty of water.", ("shield",)))
    elif t.get("ClO4-", 0) > TRACE and t.get("ammonium", 0) > TRACE:
        out.append(("ox_nh4clo4", "danger", "Drying this could leave ammonium perchlorate",
                    "Ammonium perchlorate is an explosive solid. Do not let the solution dry out, and rinse spills with plenty of water.", ("shield",)))
    if _strong_nitric(res) and org:
        out.append(("ox_nitric", "danger", "Strong nitric acid mixed with organic material",
                    f"This contains strong nitric acid and {names}. They can react violently, after a delay, and give off toxic nitrogen oxides. Do not prepare or store this mixture, "
                    "and never put it in a closed container.", ("shield", "hood")))
    elif t.get("NO3-", 0) > TRACE and org:
        out.append(("ox_nitrate", "caution", "Nitrate mixed with organic material",
                    f"This contains nitrate and {names}. The solution is stable, but the dried mixture can burn fiercely. Do not dry it or mix the solids.", ()))
    return out
