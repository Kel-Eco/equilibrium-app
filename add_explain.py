"""Why each large number changed after an addition. Everything is read from the results before and after, plus what was added.

H+ bookkeeping: solutions are neutral, so for every acid system s
    H+ taken up by s = (charge on s after) - (charge on s before) - (charge s had when it was added)
and the free H+ or OH- that a strong acid or base brings is shared out exactly between those systems, free H+ and OH-."""
import re
from math import gcd

import ph_scales
from compounds import formula_counts
from heat import CARB, PAIRS, Side, as_added
from equations import show_id as _id

NICE = {"carbonic acid": "carbonate", "boric acid": "borate", "phosphoric acid": "phosphate", "hydrofluoric acid": "fluoride", "sulfuric acid (2nd step)": "sulfate"}


_SUB, _SUP = str.maketrans("0123456789", "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089"), str.maketrans("0123456789+-", "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207a\u207b")


def pretty(f):
    """Subscripts for a chemical formula: Na2MoO4\u00b72H2O keeps its leading 2."""
    return re.sub(r"(?<=[A-Za-z)\]])\d+", lambda m: m.group().translate(_SUB), f)


def show_id(i):
    """A species with real subscripts and charge: MoO4-2 -> MoO\u2084\u00b2\u207b."""
    t = _id(i)
    m = re.match(r"^(.*?)([+-])(\d*)$", t)
    return pretty(m.group(1)) + (m.group(3) + m.group(2)).translate(_SUP) if m else pretty(t)


def _list(x):
    x = list(x)
    return x[0] if len(x) == 1 else ", ".join(x[:-1]) + " and " + x[-1]


def _num(x):
    """An amount in mol, with a readable unit."""
    a = abs(x)
    for f, u in ((1, "mol"), (1e3, "mmol"), (1e6, "\u00b5mol"), (1e9, "nmol")):
        if a * f >= 1:
            return f"{a * f:.3g} {u}"
    return f"{a * 1e9:.2g} nmol"


def _pct(f):
    p = 100 * f
    return "over 99.9%" if 99.95 <= p < 99.9999 else f"{p:.3g}%" if p >= 0.001 else "less than 0.001%"


def _name(s):
    n = NICE.get(s, s)
    return n


def ledger(was, now, brought):
    """Where the H+ went. Amounts in mol."""
    a, b = Side(was["calc"], was["calc"]["w_kg"]), Side(now["calc"], now["calc"]["w_kg"])
    acids = {k: v for k, v in brought["acids"].items() if v > 0}
    forms, z, free = as_added(b, brought)
    took = {k: b.charge(k) - a.charge(k) - z.get(k, 0) * acids.get(k, 0) for k in b.sys}
    return {"free": free, "took": took, "forms": forms, "dH": b.n.get("H+", 0) - a.n.get("H+", 0), "dOH": b.n.get("OH-", 0) - a.n.get("OH-", 0),
            "a": a, "b": b, "acids": acids}


def shifts(led, name):
    """Change of every form of one acid system beyond what was poured in, counted in units of the acid."""
    a, b, add = led["a"], led["b"], led["forms"].get(name, {})
    return {i: k * (b.n.get(i, 0) - a.n.get(i, 0) - add.get(i, 0)) for i, (k, q) in b.sys[name].items()}


def _equation(units, frm, to, water):
    """Balanced equation frm -> to. water: H+ comes from water (or OH- takes it)."""
    (k0, z0), (k1, z1) = units[frm], units[to]
    g = gcd(k0, k1)
    x0, x1 = k1 // g, k0 // g
    h = x1 * z1 - x0 * z0                                          # H+ taken up
    ox = lambda i: formula_counts(_bare(i)).get("O", 0) if k0 != k1 else 0      # only clusters take or give water
    left, right = [(x0, show_id(frm))], [(x1, show_id(to))]
    wat = x0 * ox(frm) - x1 * ox(to)                               # waters on the right
    wat += (to == "H2CO3") * x1 - (frm == "H2CO3") * x0            # CO2* is written without its water
    if h > 0:
        (left if not water else right).append((h, "H\u207a" if not water else "OH\u207b"))
        wat -= h if water else 0
    elif h < 0:
        (right if not water else left).append((-h, "H\u207a" if not water else "OH\u207b"))
        wat += -h if water else 0
    if wat:
        (right if wat > 0 else left).append((abs(int(wat)), "H\u2082O"))
    side = lambda s: " + ".join((f"{n} " if n != 1 else "") + t for n, t in s)
    return f"{side(left)} \u21cc {side(right)}"


def _bare(i):
    """Formula of an id such as Mo7O24-6 or MoO4-2 without its charge."""
    return re.sub(r"[+-]\d*$", "", i)


def reaction(led, name):
    """(equation, sentence) for the main change in one acid system, or None if nothing moved."""
    units = led["b"].sys[name]
    d = {i: v for i, v in shifts(led, name).items() if i not in PAIRS}
    took = led["took"][name]
    lose, gain = min(d, key=d.get), max(d, key=d.get)
    if d[lose] >= 0 or d[gain] <= 0:
        return None
    up = units[gain][1] / units[gain][0] > units[lose][1] / units[lose][0]
    if up != (took > 0):                                           # e.g. HCO3- goes both ways: keep the net direction
        side = [i for i in d if d[i] > 0 and (units[i][1] / units[i][0] > units[lose][1] / units[lose][0]) == (took > 0)]
        if not side:
            return None
        gain = max(side, key=lambda i: d[i])
    others = sum(-v for k, v in led["took"].items() if k != name and v * took < 0) if took > 0 else sum(v for k, v in led["took"].items() if k != name and v > 0)
    if took > 0:
        source = {"water": max(led["dOH"], 0), "acid": max(led["free"], 0) + max(-led["dH"], 0) + others}
    else:
        source = {"water": max(-led["dOH"], 0) + max(-led["free"], 0), "acid": max(led["dH"], 0) + others}
    return _equation(units, lose, gain, source["water"] > source["acid"]), lose, gain, d[gain], d[gain] * abs(units[gain][1] / units[gain][0] - units[lose][1] / units[lose][0])


def _ph(was, now, led, la, what, scale):
    p0, p1 = was["ph_scales"][scale], now["ph_scales"][scale]
    d = p1 - p0
    out, free, took = [], led["free"], led["took"]
    ordered = sorted((k for k in took), key=lambda k: -abs(took[k]))
    size = max([abs(free), abs(led["dH"]), abs(led["dOH"])] + [abs(v) for v in took.values()])
    mine = [k for k in led["acids"]]
    neutral = not mine and not free
    old = [k for k in ordered if k not in mine]
    move = f"**pH {'rose' if d > 0 else 'fell'} by {abs(d):.2f}.**" if abs(d) >= 0.005 else "**pH hardly moved.**"

    if la.get("solution"):
        out.append(f"{move} The saved solution brought its own mix of acids, bases and salts, and everything then found a new balance. **What reacted?** below shows the result.")
    elif neutral:
        wet = la["brought"]["water_g"] > 5 * la["brought"]["solute_g"]
        why = ("More water dilutes the acids and bases already there." if wet else
               f"Nothing in {what} takes up or gives off H\u207a here. Its ions surround the other ions and shield their charges, which changes how active H\u207a is and can shift the balances.")
        out.append(f"{move} {why}")
    elif free:
        acid = free > 0
        ion = "H\u207a" if acid else "OH\u207b"
        split = "gives up its first H\u207a completely" if "sulfuric acid (2nd step)" in mine else "splits completely"
        out.append(f"{move} {what} is a strong {'acid' if acid else 'base'}, so it {split} and brought {_num(free)} of {ion}.")
        sign = 1 if acid else -1
        fate = [(sign * v, f"was taken up by {_name(k)}" if acid else f"took H\u207a from {_name(k)}") for k, v in took.items()]
        fate += [(led["dH"], "stayed as free H\u207a"), (-led["dOH"], "met OH\u207b and made water")] if acid else \
                [(led["dOH"], "stayed as free OH\u207b"), (-led["dH"], "met H\u207a and made water")]
        fate = sorted((f for f in fate if f[0] > 0.0005 * abs(free)), reverse=True)[:3]
        if fate:
            tot = max(abs(free), sum(f for f, _ in fate))
            extra = sum(-v for v in took.values() if v < 0) if acid else 0
            out.append(f"Where the {ion} went" + (f", counting another {_num(extra)} given off by {_list(_name(k) for k, v in took.items() if v < -0.02 * free)}" if extra > 0.02 * abs(free) and any(v < -0.02 * free for v in took.values()) else "") + ": " + "; ".join(f"{_pct(f / tot)} {t}" for f, t in fate) + ".")
    else:
        net = sum(took[k] for k in mine)
        k = max(mine, key=lambda k: abs(took[k]))
        up = net > 0
        forms = [i for x in mine if took[x] * net > 0 and abs(took[x]) > 0.01 * abs(net) for i in led["forms"][x]] or list(led["forms"][k])
        with_it = d * net > 0 or abs(d) < 0.005
        out.append(f"{move} " + (f"The {_list(show_id(i) for i in forms)} it brought {('take up' if up else 'give off') if len(forms) > 1 else 'takes up' if up else 'gives off'} H\u207a." if with_it else
                                 f"The {show_id(max(led['forms'][k], key=led['forms'][k].get))} it brought {'takes up' if up else 'gives off'} a little H\u207a, but shielding by the added ions and the shift in the other balances outweigh it."))
    shown = 0
    for k in ordered:
        if la.get("solution") or neutral or shown == 2 or abs(took[k]) < 0.02 * size:
            continue
        x = reaction(led, k)
        if not x:
            continue
        eq, lose, gain, amount, gross = x
        shown += 1
        new = k in led["acids"]
        base = sum(led["b"].sys[k][i][0] * led["b"].n.get(i, 0) for i in led["b"].sys[k])
        verb = "taken up" if took[k] > 0 else "given off"
        share = f"{_pct(amount / base)} of all the {_name(k)} became {show_id(gain)}. " if base > 0 else ""
        if gross > 1.5 * abs(took[k]):
            share += f"Most of that H\u207a was {'supplied' if took[k] > 0 else 'taken up'} by other forms of {_name(k)}, so the net amount {verb} was only {_num(took[k])}."
        else:
            share += f"H\u207a {verb}: {_num(took[k])}."
        out.append(f"**{eq}**  \n{share}")
    if not neutral and not la.get("solution"):
        moved = abs(free) + sum(abs(took[k]) for k in mine)
        helper = next((k for k in old if abs(took[k]) > 0.5 * moved), None)
        if helper and moved > 1e-7 and abs(d) < 1:
            out.append(f"The {_name(helper)} already in the beaker absorbed most of this. That is buffering, and it keeps the pH change small.")
        elif not now["open_air"] and max(led["a"].n.get("H+", 0), led["a"].n.get("OH-", 0)) < 1e-5 * led["a"].w and not was["adds"] and (was.get("fill") or {}).get("S", 0) == 0 and moved > 0 and abs(d) >= 0.3:
            out.append("The water had no buffer, so even a small amount of H\u207a or OH\u207b moves the pH a lot.")
    if now["open_air"]:
        c0, c1 = (sum(s.n.get(i, 0) for i in s.sys.get(CARB, {})) for s in (led["a"], led["b"]))
        g = c1 - c0 - led["acids"].get(CARB, 0)
        if abs(g) > 0.02 * size:
            out.append(f"The beaker is open, so {_num(g)} of CO\u2082 {'came in from' if g > 0 else 'left to'} the air, which {'lowers' if g > 0 else 'raises'} the pH.")
    return out


def _ph_model(was, now):
    return [f"The app also changed from the {was['model']} to the {now['model']} model, which accounts for part of the change."] if was["model"] != now["model"] else []


def _kappa(was, now, what):
    c0, c1 = was["calc"], now["calc"]
    t0, t1 = ({i: l * c for i, l, c in x["kappa_terms"]} for x in (c0, c1))
    d = {i: t1.get(i, 0) - t0.get(i, 0) for i in set(t0) | set(t1)}
    rise, fall = sum(v for v in d.values() if v > 0), -sum(v for v in d.values() if v < 0)
    up = now["kappa_mScm"] > was["kappa_mScm"]
    out = ["**Conductivity " + ("rose" if up else "fell") + ".** Ions carry the current, so more ions, or faster ones, conduct better."]
    parts = lambda s, tot: _list(f"{show_id(i)} ({100 * abs(d[i]) / tot:.0f}%)" for i in sorted((i for i in d if d[i] * s > 0.05 * tot), key=lambda i: -abs(d[i]))[:3])
    if rise > 0.02 * fall and rise > 0:
        out.append(f"Gained from: {parts(1, rise)}.")
    if fall > 0.05 * rise and fall > 0:
        fast = [i for i in ("H+", "OH-") if -d.get(i, 0) > 0.3 * fall]
        out.append(f"Lost from: {parts(-1, fall)}." + (f" {show_id(fast[0])} moves several times faster than other ions, so losing it matters more." if fast else ""))
    if c1["r_I"] < 0.97:
        out.append(f"Crowding: at this ionic strength ions hold each other back, so the solution conducts {100 * c1['r_I']:.0f}% of what the same ions would in very dilute water (it was {100 * c0['r_I']:.0f}% before).")
    if abs(now["T"] - was["T"]) > 0.4:
        out.append(f"The temperature change of {now['T'] - was['T']:+.1f} \u00b0C adds about {2 * (now['T'] - was['T']):+.0f}%.")
    known = {i for i, _, _ in c1["kappa_terms"]}
    lost = [i for i, m in c1["molality"].items() if c1["charges"].get(i, 0) and i not in known and m * c1["charges"][i] ** 2 > 0.02 * now["I"]]
    if lost:
        out.append("Not counted, because the app has no mobility for them: " + ", ".join(show_id(i) for i in lost) + ".")
    return out


def _temp(was, now, what):
    x, dT = now["adds"][-1], now["T"] - was["T"]
    out = [f"**Temperature {'rose' if dT > 0 else 'fell'} by {abs(dT):.2f} \u00b0C.**" if abs(dT) >= 0.005 else "**Temperature hardly moved.**"]
    if x["compound"].startswith("saved solution:"):
        out.append("The saved solution is taken to be at the starting temperature, and heat of mixing is not included.")
    elif x["dH"] is None:
        out.append(f"The app has no heat of solution for {what}, so its own heat is left out. The real solution may warm or cool.")
    elif x["dH"] == 0:
        out.append(f"{what} takes in or gives off no heat when it dissolves, in the app's data.")
    else:
        out.append(f"Dissolving {what} {'gives off' if x['dH'] < 0 else 'takes in'} {abs(x['dH']):.3g} kJ per mole. Here {_num(x['mol'])} dissolved: {abs(x['dH'] * x['mol']):.3g} kJ.")
    rx = x["rxn"]
    if not rx["ok"]:
        out.append("The heat of the reactions could not be worked out for this mixture.")
    big = sorted((p for p in rx["parts"] if abs(p[2]) > 0.02 * max(abs(rx["kJ"]), abs(x["q_kJ"]), 0.02)), key=lambda p: -abs(p[2]))[:3]
    if big:
        say = lambda k, n, q: ((f"H\u207a and OH\u207b made {_num(n)} of water" if n > 0 else f"{_num(n)} of water split up") if k == "water" else
                               f"{_name(k)} {'took up' if n > 0 else 'gave off'} {_num(n)} of H\u207a" if n else f"{_name(k)} changed form") + f" ({abs(q):.3g} kJ {'given off' if q < 0 else 'taken in'})"
        out.append(f"The reactions {'gave off' if rx['kJ'] < 0 else 'took in'} {abs(rx['kJ']):.3g} kJ in all: " + "; ".join(say(*p) for p in big) + ".")
    if rx["unknown"]:
        out.append(f"The app has no reaction heat for {_list(_name(k) for k in rx['unknown'])}, so that part is left out.")
    if abs(dT) >= 0.005:
        out.append(f"That heat is shared by {x['mass_g']:.0f} g of solution.")
    return out


def _ionic(was, now, what):
    t = [{i: 0.5 * m * r["calc"]["charges"].get(i, 0) ** 2 for i, m in r["calc"]["molality"].items()} for r in (was, now)]
    d = {i: t[1].get(i, 0) - t[0].get(i, 0) for i in set(t[0]) | set(t[1])}
    dI, z = now["I"] - was["I"], now["calc"]["charges"]
    top = sorted((i for i in d if d[i] * dI > 0), key=lambda i: -abs(d[i]))
    tot = sum(abs(d[i]) for i in top)
    top = [i for i in top if abs(d[i]) > 0.03 * tot][:3]
    if abs(dI) < 1e-6 or not top:
        return ["**Ionic strength hardly moved.** Almost no ions were added or lost."]
    out = [f"**Ionic strength {'rose' if dI > 0 else 'fell'}.** It counts all ions, weighted by charge squared.",
           ("Mostly from " if dI > 0 else "Mostly from less ") + _list(f"{show_id(i)} ({100 * abs(d[i]) / tot:.0f}%)" for i in top) + "."]
    big = [i for i in top if abs(z.get(i, 0)) > 1]
    if big:
        q = abs(z[big[0]])
        out.append(f"{show_id(big[0])} has a charge of {q}, so each one counts {q * q} times as much as a single charge.")
    if dI < 0 and now["calc"]["water_g"] - was["calc"]["water_g"] > 1:
        out.append("Added water spreads the ions out.")
    return out


def _volume(was, now, b):
    g, dV = b["water_g"] + b["solute_g"], now["volume_mL"] - was["volume_mL"]
    out = [f"**Volume changed by {dV:+.2f} mL.** You added {g:.4g} g: {b['solute_g']:.3g} g of dissolved chemical and {b['water_g']:.3g} g of water."]
    if b["solute_g"] > 0.2 * g:
        out.append("Dissolved material takes up less room than its weight in water, so the volume grows by fewer mL than the grams added.")
    if abs(now["T"] - was["T"]) > 1:
        out.append(f"The {'warmer' if now['T'] > was['T'] else 'cooler'} solution also {'expanded' if now['T'] > was['T'] else 'shrank'} slightly.")
    out.append("The app uses one average density rule for every chemical, so this is an estimate.")
    return out


def _density(was, now):
    f0, f1, d = was["calc"]["frac"], now["calc"]["frac"], now["density_g_mL"] - was["density_g_mL"]
    if abs(d) < 5e-6:
        return ["**Density hardly moved.**"]
    out = [f"**Density {'rose' if d > 0 else 'fell'}.** Dissolved material went from {1000 * f0:.4g} to {1000 * f1:.4g} g per kg of solution, and each g per kg adds about 0.00075 g/mL."]
    dw = now["calc"]["rho_w"] - was["calc"]["rho_w"]
    if abs(dw) > 0.1 * abs(d):
        out.append(f"The temperature change moved the density of the water itself by {dw:+.4f} g/mL.")
    return out


def table(was, now):
    """Species whose amount changed, largest first: rows for the What reacted? table."""
    a, b = Side(was["calc"], was["calc"]["w_kg"]), Side(now["calc"], now["calc"]["w_kg"])
    rows = []
    for i in set(a.n) | set(b.n):
        x, y = a.n.get(i, 0), b.n.get(i, 0)
        if max(x, y) > 1e-9 and abs(y - x) > 0.005 * max(x, y):
            rows.append((abs(y - x), i, x, y))
    return [(show_id(i), _num(x) if x > 1e-12 else "0", _num(y) if y > 1e-12 else "0", "rose" if y > x else "fell") for _, i, x, y in sorted(rows, reverse=True)]


def explain(was, now, la, formula, scale):
    """{'pH': [paragraphs], 'kappa': ..., 'T', 'I', 'V', 'rho', 'table': rows} for the last addition."""
    led = ledger(was, now, la["brought"])
    what = "the saved solution" if la.get("solution") else pretty(formula)
    ph = _ph(was, now, led, la, what, scale) + _ph_model(was, now)
    return {"pH": ph, "kappa": _kappa(was, now, what), "T": _temp(was, now, what), "I": _ionic(was, now, what), "V": _volume(was, now, la["brought"]),
            "rho": _density(was, now), "table": table(was, now), "ledger": led}


def text(lines):
    """Markdown for one explanation."""
    return "\n\n".join(l.replace("CO\u2082*", "CO\u2082\\*").replace("~", "\\~") for l in lines)


def other_change(key, was, now, temp_x):
    """Why a number moved after heating, cooling or opening the lid. temp_x: the temperature explanation, or None."""
    dT = now["T"] - was["T"]
    d = {"pH": now["pH"] - was["pH"], "kappa": now["kappa_mScm"] - was["kappa_mScm"], "T": dT, "I": now["I"] - was["I"], "V": now["volume_mL"] - was["volume_mL"],
         "rho": now["density_g_mL"] - was["density_g_mL"]}[key]
    if abs(dT) > 0.005:
        hot = dT > 0
        if temp_x and key in ("pH", "kappa"):
            row = temp_x["rows"][0] if key == "pH" else temp_x["rows"][-1]
            return [f"**{row[0]}: {row[1]} \u2192 {row[2]}.** {row[3]}"]
        return {"T": [f"**You {'heated' if hot else 'cooled'} the beaker** from {was['T']:.4g} to {now['T']:.4g} \u00b0C."],
                "V": [f"**{'Warm water expands' if hot else 'Cooling changes the volume of the water'}.** Nothing was added or lost."],
                "rho": [f"**The same mass now fills {'more' if d < 0 else 'less'} space,** because the temperature changed."],
                "I": ["**Ionic strength** moves only if acids, bases or ion pairs shift with temperature."]}.get(key, ["**The temperature change** moved this value."])
    s0, s1 = (Side(r["calc"], r["calc"]["w_kg"]) for r in (was, now))
    g = sum(s1.n.get(i, 0) for i in s1.sys.get(CARB, {})) - sum(s0.n.get(i, 0) for i in s0.sys.get(CARB, {}))
    gas = f"{_num(g)} of CO\u2082 {'came in from' if g > 0 else 'left to'} the air." if abs(g) > 1e-12 else "No CO\u2082 moved."
    if abs(g) <= 1e-12:
        return [f"**No change.** {gas}"]
    return {"pH": [f"**{gas}**", "CO\u2082 forms carbonic acid in water, which gives off H\u207a, so " + ("taking it in lowers the pH." if g > 0 else "losing it raises the pH."),
                   "**CO\u2082 + H\u2082O \u21cc HCO\u2083\u207b + H\u207a**"],
            "kappa": [f"**{gas}** That changes the amounts of H\u207a, OH\u207b, HCO\u2083\u207b and CO\u2083\u00b2\u207b, which carry current."],
            "I": [f"**{gas}** That changes the amounts of charged carbonate species."],
            "T": ["**No change.** The app ignores the small heat of CO\u2082 moving in or out."]}.get(key, [f"**Hardly any change.** {gas} Its mass is very small."])
