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

NICE = {"carbonic acid": "carbonate", "boric acid": "borate", "phosphoric acid": "phosphate", "hydrofluoric acid": "fluoride", "sulfuric acid (2nd step)": "sulfate",
        "acetic acid": "acetate", "ascorbic acid": "ascorbate", "citric acid": "citrate", "formic acid": "formate", "oxalic acid": "oxalate",
        "phthalic acid": "phthalate", "tartaric acid": "tartrate", "tris": "Tris"}
# species by name, so that an abbreviation such as Cit is never left unexplained: (words, more than one thing?)
WORDS = {"CH3COOH": "acetic acid", "CH3COO-": "acetate ions", "NH4+": "ammonium ions", "NH3": "ammonia", "H2Asc": "ascorbic acid", "HAsc-": "ascorbate ions",
         "Asc-2": "ascorbate ions", "H3BO3": "boric acid", "H2BO3-": "borate ions", "H2CO3": "dissolved CO\u2082", "HCO3-": "bicarbonate ions", "CO3-2": "carbonate ions",
         "H3Cit": "citric acid", "H2Cit-": "dihydrogen citrate ions", "HCit-2": "hydrogen citrate ions", "Cit-3": "citrate ions", "HCOOH": "formic acid", "HCOO-": "formate ions",
         "HF": "hydrofluoric acid", "F-": "fluoride ions", "H2MoO4": "molybdic acid", "HMoO4-": "hydrogen molybdate ions", "MoO4-2": "molybdate ions",
         "Mo7O24-6": "heptamolybdate ions", "H2Ox": "oxalic acid", "HOx-": "hydrogen oxalate ions", "Ox-2": "oxalate ions", "H3PO4": "phosphoric acid",
         "H2PO4-": "dihydrogen phosphate ions", "HPO4-2": "hydrogen phosphate ions", "PO4-3": "phosphate ions", "H2Phth": "phthalic acid", "HPhth-": "hydrogen phthalate ions",
         "Phth-2": "phthalate ions", "HSO4-": "hydrogen sulfate ions", "SO4-2": "sulfate ions", "H2Tart": "tartaric acid", "HTart-": "hydrogen tartrate ions",
         "Tart-2": "tartrate ions", "TrisH+": "protonated Tris ions", "Tris": "Tris"}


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
    wat += (frm == "H2BO3-") * x0 - (to == "H2BO3-") * x1          # B(OH)4- holds one more water than its id says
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
    water = source["water"] > source["acid"]
    return (_equation(units, lose, gain, False), lose, gain, d[gain],
            d[gain] * abs(units[gain][1] / units[gain][0] - units[lose][1] / units[lose][0]), water)


def _words(ids):
    """('citrate ions (Cit3-)', plural) for a list of species."""
    t = _list(f"{WORDS[i]} ({show_id(i)})" if i in WORDS else show_id(i) for i in ids)
    return t, len(ids) > 1 or any(WORDS.get(i, "").endswith("ions") for i in ids)


def _cap(t):
    return t[:1].upper() + t[1:]


def _details(led, k, x):
    """How much of acid system k reacted."""
    eq, lose, gain, amount, gross, water = x
    t = led["took"][k]
    base = sum(led["b"].sys[k][i][0] * led["b"].n.get(i, 0) for i in led["b"].sys[k])
    whole = k if led["b"].z.get(lose) == 0 and k.endswith("acid") and k != CARB else _name(k)
    out = f"{_cap(_pct(amount / base))} of the {whole} in the beaker became {show_id(gain)}. " if base > 0 else ""
    if gross > 1.5 * abs(t):
        return out + (f"Most of the H\u207a for this came from other {_name(k)} species, so only {_num(t)} was taken from the rest of the solution." if t > 0 else
                      f"Most of this H\u207a was taken up by other {_name(k)} species, so only {_num(t)} reached the rest of the solution.")
    return out + f"That {'took up' if t > 0 else 'released'} {_num(t)} of H\u207a."


WATER = "H\u2082O \u21cc H\u207a + OH\u207b"
RIGHT, LEFT = "shifts right, \u2192", "shifts left, \u2190"
METALS = {"Ca+2": "Ca\u00b2\u207a", "Mg+2": "Mg\u00b2\u207a"}


def _shift(eq, way):
    return f"**{eq}** &nbsp; ({way})"


CO2_STEPS = ("CO\u2082 first forms a covalent C\u2013O bond with water, making carbonic acid (H\u2082CO\u2083). One of its O\u2013H bonds then breaks, which releases H\u207a")


def _bond(k, gain, up):
    """What kind of bond forms or breaks when acid system k takes up (up) or gives off H+."""
    if k == "boric acid":
        return ("B(OH)\u2084\u207b lets go of the OH\u207b that was held by a covalent B\u2013O bond, and that OH\u207b combines with H\u207a to make water" if up else
                "Boric acid does not break off its own H\u207a. Its boron forms a covalent B\u2013O bond with OH\u207b from a water molecule, which leaves H\u207a behind")
    kind = {"ammonium": "N\u2013H", "tris": "N\u2013H", "hydrofluoric acid": "H\u2013F"}.get(k, "O\u2013H")
    if up:
        t = {"N\u2013H": "Each H\u207a forms a covalent N\u2013H bond, using the nitrogen's lone pair of electrons", "H\u2013F": "Each H\u207a forms a covalent H\u2013F bond"}.get(
            kind, f"Each H\u207a forms a covalent O\u2013H bond with an oxygen on the {_name(k)}")
        if k == CARB and gain == "H2CO3":
            t = ("Each H\u207a forms a covalent O\u2013H bond with an oxygen on HCO\u2083\u207b, making carbonic acid (H\u2082CO\u2083). Nearly all of it then breaks a C\u2013O bond, "
                 "which leaves CO\u2082 and water")
        if k == "molybdate" and "7" in gain:
            t += ", and the molybdate groups join through covalent Mo\u2013O\u2013Mo bridges, releasing water"
        return t
    if k == CARB and gain != "CO3-2":
        return CO2_STEPS
    if k == "molybdate" and gain == "MoO4-2":
        return "Water breaks some of the covalent Mo\u2013O\u2013Mo bridges or O\u2013H bonds in the molybdate, which releases H\u207a"
    return f"A covalent {kind} bond breaks each time, which releases H\u207a"


def _charge(led, k, x):
    """Charge bookkeeping for one H+ moved in system k."""
    lose, gain = x[1], x[2]
    units = led["b"].sys[k]
    z = units[lose][1] if led["took"][k] > 0 else units[gain][1]
    if led["took"][k] > 0:
        return f"cancels one negative charge on the {_name(k)}" if z < 0 else f"gives the {_name(k)} one positive charge"
    return f"leaves one negative charge behind on the {_name(k)}" if z < 0 else f"carries away the positive charge that the {_name(k)} had"


def _spectators(led, la, acid):
    """A sentence about the ions that came along and do not bond with anything."""
    ids = [i for i, n in la["brought"]["ions"].items() if n > 0 and i not in ("SbOTart-",) and i not in METALS]
    out = ""
    if ids:
        out = f"The {_list(show_id(i) for i in ids)} ions that came with it form no bonds. Water molecules simply surround them (ion\u2013dipole attraction)."
    if "SbOTart-" in la["brought"]["ions"]:
        out += (" " if out else "") + "The antimony stays held by the tartrate in a coordination complex (a chelate). The app treats that complex as one ion that does not react."
    return out


def _ph(was, now, led, la, what, scale):
    p0, p1 = was["ph_scales"][scale], now["ph_scales"][scale]
    d = p1 - p0
    a, b = led["a"], led["b"]
    free, took, mine = led["free"], led["took"], list(led["acids"])
    ordered = sorted(took, key=lambda k: -abs(took[k]))
    size = max([abs(free), abs(led["dH"]), abs(led["dOH"])] + [abs(v) for v in took.values()])
    old = [k for k in ordered if k not in mine]
    made = max(-free, 0.0) - led["dOH"]                     # > 0: H+ and OH- recombined to this much water; < 0: water split
    moves = abs(d) >= 0.005
    n = 2 if abs(d) >= 0.02 else 3
    out = [f"**pH {'rose' if d > 0 else 'fell'} by {abs(d):.{n}f}, from {p0:.{n}f} to {p1:.{n}f}.**" if moves else f"**pH hardly changed. It is still {p1:.2f}.**"]
    final = "rises" if d > 0 else "falls"
    balance = " The app finds the pH by solving for the one H\u207a value at which all the charges add up to zero."

    if la.get("solution"):
        out.append("The saved solution contains its own acids, bases and salts. They mixed with what was already in the beaker, and every equilibrium shifted until it was balanced again. "
                   "See **What reacted?** under the numbers for the result.")
        return out
    spect = _spectators(led, la, free > 0)
    if not mine and not free:
        if la["brought"]["water_g"] > 5 * la["brought"]["solute_g"]:
            out.append("You added mostly water, which dilutes the acids and bases already in the beaker. Their equilibria shift to match the lower concentrations.")
        else:
            out.append(f"{_cap(what)} does not bond with H\u207a or OH\u207b, and it does not release any.")
            if spect:
                out.append(spect)
            out.append("Its ions do attract H\u207a, OH\u207b and the other ions and partly shield them from each other. That changes how strongly they act (their activity)"
                       + (", so the equilibria shift a little and pH " + final + "." if moves else ", but too little to change the pH noticeably."))
        return out

    shown = []
    used_water = False

    def water_step(lead_right, lead_left):
        """The water equilibrium, when it moved by a share worth showing."""
        nonlocal used_water
        used_water = True
        if made < 0:
            out.append(f"{lead_right}  \n{_shift(WATER, RIGHT)}")
        else:
            out.append(f"{lead_left}  \n{_shift(WATER, LEFT)}")

    def system_step(k, lead):
        x = reaction(led, k)
        if not x:
            return None
        out.append(f"{lead}  \n{_shift(x[0], RIGHT)}  \n{_bond(k, x[2], took[k] > 0)}. {_details(led, k, x)}")
        shown.append(k)
        return x

    if free:
        acid = free > 0
        ion = "H\u207a" if acid else "OH\u207b"
        first = acid and "sulfuric acid (2nd step)" in mine
        out.append(f"{_cap(what)} is a strong {'acid' if acid else 'base'}. " + (
            f"Every molecule gives up its first H\u207a, which released {_num(free)} of H\u207a." if first else f"It splits completely in water, which released {_num(free)} of {ion}."))
        if first and took["sulfuric acid (2nd step)"] < -0.02 * free:
            system_step("sulfuric acid (2nd step)", "The hydrogen sulfate that is left can give up its second H\u207a:")
        own = {k: -v for k, v in took.items() if acid and v < -0.02 * free}
        fate = [(v if acid else -v, f"bonded to {_name(k)}" if acid else f"took H\u207a from {_name(k)}, making water") for k, v in took.items()]
        fate += [(led["dH"], "stayed as free H\u207a"), (-led["dOH"], "combined with OH\u207b to make water")] if acid else \
                [(led["dOH"], "stayed as free OH\u207b"), (-led["dH"], "combined with free H\u207a to make water")]
        fate = sorted((f for f in fate if f[0] > 0.0005 * abs(free)), reverse=True)[:3]
        if fate:
            tot = max(abs(free), sum(f for f, _ in fate))
            out.append((f"Of all the H\u207a released:" if own else f"Of this {ion}:") + "\n" + "\n".join(f"- {_cap(_pct(f / tot))} {t}" for f, t in fate))
        for k in ordered:
            if k in shown or len(shown) >= 2 or abs(took[k]) < 0.02 * size or (took[k] > 0) != acid:
                continue
            system_step(k, ("The " + _name(k) + " already in the beaker " + ("bonds with added H\u207a:" if acid else "gives up H\u207a, which the added OH\u207b removes as water:")))
        more = f"More {ion} in the water means H\u207a and OH\u207b meet more often, so they recombine faster than water splits."
        if made > 0:
            water_step("", f"{more} This pushes the water equilibrium toward H\u2082O, until the two rates match again:")
        if moves and (d < 0) == acid:
            out.append("At the new balance there is more free H\u207a and less OH\u207b, so pH is lower." if acid else "At the new balance there is more OH\u207b and less free H\u207a, so pH is higher.")
        ions = [i for i in la["brought"]["ions"] if b.z.get(i, 0) * (-1 if acid else 1) > 0]
        if ions:
            out.append(f"**Charge check:** the {_list(show_id(i) for i in ions)} that came with it balances the charge of the {ion}, or of whatever the {ion} reacted to form." + balance)
        elif first:
            out.append("**Charge check:** each H\u207a released leaves one negative charge on the sulfate, so + and \u2212 stay equal." + balance)
    else:
        net = sum(took[k] for k in mine)
        up = net > 0
        k = max(mine, key=lambda k: abs(took[k]))
        forms = [i for j in mine if took[j] * net > 0 and abs(took[j]) > 0.01 * abs(net) for i in led["forms"][j]] or list(led["forms"][k])
        give, take = ([j for j in mine if took[j] * g > 0 and abs(took[j]) > 0.05 * abs(took[k])] for g in (-1, 1))
        givers = [j for j in old if took[j] * net < 0 and abs(took[j]) > 0.3 * abs(net)]
        both = bool(give and take)                # e.g. ammonium carbonate: one ion gives H+ to the other
        words, many = _words([i for j in give + take for i in led["forms"][j]] if both else forms)
        adds = both or any(i in WORDS and WORDS[i].lower() not in what.lower() for i in forms)
        out.append(f"{_cap(what)} adds {words} to the water." if adds else f"{_cap(what)} dissolves in the water.")
        if spect:
            out.append(spect)
        agrees = d * net > 0 or not moves
        splits = up and made < 0 and -made > 0.3 * abs(net)
        x = None
        if both:
            g, t = max(give, key=lambda j: -took[j]), max(take, key=lambda j: took[j])
            system_step(g, f"The {_name(g)} gives up H\u207a:")
            system_step(t, f"The {_name(t)} bonds with H\u207a:")
            q = [sum(abs(took[j]) for j in s_) for s_ in (give, take)]
            out.append(f"Most of the H\u207a passes from the {_name(g)} to the {_name(t)}. " if min(q) > 0.5 * max(q) else "")
            out[-1] += ("The two nearly cancel, so the pH barely moves." if not moves else
                        f"{'More is bonded than given up' if up else 'More is given up than bonded'} ({_num(q[1] if up else q[0])} against {_num(q[0] if up else q[1])}), so free H\u207a "
                        f"{'falls and pH rises' if up else 'rises and pH falls'}." if agrees else f"The two nearly cancel, so activity effects decide and pH {final}.")
            out.append("**Charge check:** moving an H\u207a from one ion to another moves its charge with it, so + and \u2212 stay equal." + balance)
        else:
            kw, many = _words(list(led["forms"][k]))
            they = f"The {kw}" if adds else "It"
            many = many and adds
            s1 = "" if many else "s"
            x = system_step(k, f"{they} bond{s1} with free H\u207a:" if up else
                            ("It bonds with OH\u207b from water:" if k == "boric acid" and not many else f"{they} react{s1} with water and release{s1} H\u207a:" if any("7" in i for i in led["forms"][k]) else f"{they} give{s1} up H\u207a:"))
            if givers:
                for j in givers[:1]:
                    system_step(j, f"That {'lowers' if up else 'raises'} free H\u207a, so the {_name(j)} already in the beaker "
                                + ("gives up H\u207a to replace most of it:" if up else "bonds with most of it:"))
                if agrees and moves:
                    out.append(f"The replacement is not quite complete, so there is {'less' if up else 'more'} free H\u207a at the new balance and pH is {'higher' if up else 'lower'}." if up else
                               "A little stays free, so there is more free H\u207a at the new balance and pH is lower.")
            elif splits:
                water_step("That lowers free H\u207a, so more water splits to replace part of it:", "")
                out.append(f"The {_name(k)} bonds with most of that new H\u207a too, and the OH\u207b stays behind. At the new balance there is less free H\u207a and more OH\u207b, so pH is higher."
                           if moves and agrees else f"The {_name(k)} bonds with most of that new H\u207a too.")
                out.append("**Why more water splits:** water is always splitting into H\u207a and OH\u207b, and the two are always recombining (autoionization). With less free H\u207a they recombine less often, "
                           f"while the splitting carries on. OH\u207b builds up until the two rates match again. The overall reaction of the {_name(k)} with water is called {'base ionization' if x and b.z.get(x[1]) == 0 else 'hydrolysis'}"
                           + (f":  \n**{_equation(b.sys[k], x[1], x[2], True)}**" if x else "."))
            else:
                if made > 0 and not up:
                    water_step("", "With more H\u207a in the water, H\u207a and OH\u207b meet and recombine more often. That pushes the water equilibrium toward H\u2082O until the two rates match again:")
                elif made < 0 and up:
                    water_step("That lowers free H\u207a, so H\u207a and OH\u207b recombine less often and slightly more water splits:", "")
                if moves and agrees:
                    out.append("At the new balance there is less free H\u207a and more OH\u207b, so pH is higher." if up else
                               "At the new balance there is more free H\u207a and less OH\u207b, so pH is lower.")
            if not agrees:
                out.append(f"Alone, that would {'raise' if up else 'lower'} the pH. Here other effects are larger: the added ions change how strongly H\u207a acts (its activity) and shift the other equilibria, so pH {final}.")
            elif not moves:
                out.append("The shift is too small to change the pH noticeably.")
            if x:
                one = _charge(led, k, x)
                if givers and reaction(led, givers[0]):
                    other = _charge(led, givers[0], reaction(led, givers[0]))
                    t = f"each H\u207a that bonds {one if up else other}, and each H\u207a given up {other if up else one}. The two match, so + and \u2212 stay equal."
                elif splits:
                    t = (f"each H\u207a bonded {one}, and the OH\u207b left behind {'takes its place' if 'cancels' in one else 'balances it'}. "
                         f"The {_name(k)} bonded {_num(net)} of H\u207a, and OH\u207b rose by {_num(led['dOH'])}.")
                else:
                    t = f"each H\u207a {'bonded' if up else 'given up'} {one}, so + and \u2212 stay equal."
                out.append("**Charge check:** " + t + balance)
    moved = abs(free) + sum(abs(took[k]) for k in mine)
    helper = next((k for k in old if abs(took[k]) > 0.5 * moved), None)
    if helper and moved > 1e-7 and abs(d) < 1 and not any("Alone, that would" in t for t in out):
        out.append(f"**Buffering:** the {_name(helper)} already in the beaker {'bonded with' if took[helper] > 0 else 'supplied'} most of the H\u207a involved, so the pH changed only a little.")
    elif not now["open_air"] and max(a.n.get("H+", 0), a.n.get("OH-", 0)) < 1e-5 * a.w and not was["adds"] and (was.get("fill") or {}).get("S", 0) == 0 and moved > 0 and abs(d) >= 0.3:
        out.append("**Why such a big change?** The water had no buffer" + (", so even a very small amount of H\u207a or OH\u207b moves the pH a lot." if moved < 5e-4 else " to absorb the added acid or base."))
    if now["open_air"]:
        c0, c1 = (sum(s_.n.get(i, 0) for i in s_.sys.get(CARB, {})) for s_ in (a, b))
        g = c1 - c0 - led["acids"].get(CARB, 0)
        if abs(g) > 0.02 * size:
            out.append(f"The beaker is open, so {_num(g)} of CO\u2082 also {'came in from' if g > 0 else 'left to'} the air. Alone, that {'lowers' if g > 0 else 'raises'} the pH.")
    if CARB in shown and any(b.n.get(p, 0) > 0.02 * sum(b.n.get(i, 0) for i in b.sys[CARB]) for p in PAIRS):
        out.append("Some of the carbonate is also held in ion pairs with Mg\u00b2\u207a and Ca\u00b2\u207a, by the attraction of opposite charges.")
    metal = [m for i, m in METALS.items() if b.n.get(i, 0) > 1e-5 * b.w]
    grab = [k for k in ("citric acid", "tartaric acid", "oxalic acid") if sum(b.n.get(i, 0) for i in b.sys.get(k, {})) > 1e-5 * b.w]
    if metal and grab:
        out.append(f"**Left out:** in a real solution, {_list(metal)} also form{'s' if len(metal) == 1 else ''} coordination complexes with {_list(_name(k) for k in grab)}. The app does not calculate them yet, so the real pH and free "
                   "ion amounts will differ.")
    return [t for t in out if t]


def _ph_model(was, now):
    return [f"Part of this change is not chemical: the app switched from the {was['model']} to the {now['model']} activity model to suit the new solution."] if was["model"] != now["model"] else []


def _from(a, b):
    return "almost 0" if a < 1e-3 * b else f"{a:.4g}"


def _kappa(was, now, what):
    c0, c1 = was["calc"], now["calc"]
    t0, t1 = ({i: l * c for i, l, c in x["kappa_terms"]} for x in (c0, c1))
    d = {i: t1.get(i, 0) - t0.get(i, 0) for i in set(t0) | set(t1)}
    rise, fall = sum(v for v in d.values() if v > 0), -sum(v for v in d.values() if v < 0)
    up = now["kappa_mScm"] > was["kappa_mScm"]
    f, unit = (1, "mS/cm") if now["kappa_mScm"] >= 0.01 else (1000, "\u00b5S/cm")
    out = [f"**Conductivity {'rose' if up else 'fell'} from {_from(was['kappa_mScm'] * f, now['kappa_mScm'] * f)} to {now['kappa_mScm'] * f:.4g} {unit}.**",
           "Ions carry electric current through the solution. More ions, or faster-moving ones, conduct better."]
    parts = lambda s, tot: _list(f"{show_id(i)} ({100 * abs(d[i]) / tot:.0f}%)" for i in sorted((i for i in d if d[i] * s > 0.05 * tot), key=lambda i: -abs(d[i]))[:3])
    if rise > 0.02 * fall and rise > 0:
        out.append(f"Ions that increased, with their share of the gain: {parts(1, rise)}.")
    if fall > 0.05 * rise and fall > 0:
        fast = [i for i in ("H+", "OH-") if -d.get(i, 0) > 0.3 * fall]
        out.append(f"Ions that decreased, with their share of the loss: {parts(-1, fall)}." + (f" {show_id(fast[0])} moves several times faster than most ions, so losing it matters more." if fast else ""))
    if c1["r_I"] < 0.97:
        out.append(f"Ions slow each other down when they are crowded. This solution conducts {100 * c1['r_I']:.0f}% as well as it would without crowding. Before the addition it was {100 * c0['r_I']:.0f}%.")
    if abs(now["T"] - was["T"]) > 0.4:
        out.append(f"The solution also became {abs(now['T'] - was['T']):.1f} \u00b0C {'warmer' if now['T'] > was['T'] else 'cooler'}, which {'adds' if now['T'] > was['T'] else 'removes'} about {2 * abs(now['T'] - was['T']):.0f}%.")
    known = {i for i, _, _ in c1["kappa_terms"]}
    lost = [i for i, m in c1["molality"].items() if c1["charges"].get(i, 0) and i not in known and m * c1["charges"][i] ** 2 > 0.02 * now["I"]]
    if lost:
        out.append(f"The app has no conductivity value for {_list(show_id(i) for i in lost)}, so the real conductivity is higher than shown.")
    return out


def _temp(was, now, what):
    x, dT = now["adds"][-1], now["T"] - was["T"]
    out = [f"**Temperature {'rose' if dT > 0 else 'fell'} by {abs(dT):.2f} \u00b0C, from {was['T']:.2f} to {now['T']:.2f} \u00b0C.**" if abs(dT) >= 0.005 else "**Temperature hardly changed.**"]
    if x["compound"].startswith("saved solution:"):
        out.append("The app assumes the saved solution is at the same temperature as the beaker. It counts heat from reactions, but not the small heat of mixing.")
    elif x["dH"] is None:
        out.append(f"The app has no value for the heat released or absorbed when {what} dissolves, so that part is left out. The real solution may warm or cool.")
    elif x["dH"] == 0:
        out.append(f"According to the app's data, {what} neither absorbs nor releases heat when it dissolves.")
    else:
        out.append(f"Dissolving {what} {'releases' if x['dH'] < 0 else 'absorbs'} heat: {abs(x['dH']):.3g} kJ per mole. You added {_num(x['mol'])}, so that is {abs(x['dH'] * x['mol']):.3g} kJ.")
    rx = x["rxn"]
    if not rx["ok"]:
        out.append("The heat of the reactions could not be worked out for this mixture.")
    big = sorted((p for p in rx["parts"] if abs(p[2]) > 0.02 * max(abs(rx["kJ"]), abs(x["q_kJ"]), 0.02 * x["mass_g"] / 50)), key=lambda p: -abs(p[2]))[:3]
    if big:
        say = lambda k, n, q: ((f"H\u207a and OH\u207b combined to make {_num(n)} of water" if n > 0 else f"{_num(n)} of water split into H\u207a and OH\u207b") if k == "water" else
                               f"the {_name(k)} {'took up' if n > 0 else 'gave up'} {_num(n)} of H\u207a") + f": {abs(q):.3g} kJ {'released' if q < 0 else 'absorbed'}"
        out.append(f"The reactions that followed {'released' if rx['kJ'] < 0 else 'absorbed'} {abs(rx['kJ']):.3g} kJ in total:\n" + "\n".join("- " + _cap(say(*p)) for p in big))
    if rx["unknown"]:
        out.append(f"The app has no heat value for the reactions of {_list(_name(k) for k in rx['unknown'])}, so that part is left out.")
    if abs(dT) >= 0.005:
        out.append(f"The {x['mass_g']:.0f} g of solution {'absorbed' if dT > 0 else 'supplied'} that heat and {'warmed' if dT > 0 else 'cooled'} by {abs(dT):.2f} \u00b0C.")
    return out


def _ionic(was, now, what):
    t = [{i: 0.5 * m * r["calc"]["charges"].get(i, 0) ** 2 for i, m in r["calc"]["molality"].items()} for r in (was, now)]
    d = {i: t[1].get(i, 0) - t[0].get(i, 0) for i in set(t[0]) | set(t[1])}
    dI, z = now["I"] - was["I"], now["calc"]["charges"]
    top = sorted((i for i in d if d[i] * dI > 0), key=lambda i: -abs(d[i]))
    tot = sum(abs(d[i]) for i in top)
    top = [i for i in top if abs(d[i]) > 0.03 * tot][:3]
    if abs(dI) < 1e-6 or not top:
        return ["**Ionic strength hardly changed.** Almost no ions were added or removed."]
    out = [f"**Ionic strength {'rose' if dI > 0 else 'fell'} from {_from(was['I'], now['I'])} to {now['I']:.3g} mol/kg.**",
           "Ionic strength measures how many ions are in the solution. Ions with more charge count for more.",
           f"Ions behind most of the {'increase' if dI > 0 else 'decrease'}, with their share: " + _list(f"{show_id(i)} ({100 * abs(d[i]) / tot:.0f}%)" for i in top) + "."]
    big = [i for i in top if abs(z.get(i, 0)) > 1]
    if big:
        q = abs(z[big[0]])
        out.append(f"Each {show_id(big[0])} ion has {q} charges, so it counts {q} \u00d7 {q} = {q * q} times as much as an ion with one charge.")
    if dI < 0 and now["calc"]["water_g"] - was["calc"]["water_g"] > 1:
        out.append("The water you added also dilutes the ions.")
    return out


def _volume(was, now, b):
    g, dV = b["water_g"] + b["solute_g"], now["volume_mL"] - was["volume_mL"]
    out = [f"**Volume {'rose' if dV > 0 else 'fell'} by {abs(dV):.2f} mL.**", f"You added {g:.4g} g in total" + (f": {b['solute_g']:.3g} g of chemical and {b['water_g']:.3g} g of water that came with it." if b["water_g"] > 0.005 * g else ".")]
    if b["solute_g"] > 0.2 * g:
        out.append("Ions pull the water molecules around them closer together (electrostriction), so the volume grows by fewer mL than the number of grams you added.")
    if abs(now["T"] - was["T"]) > 1:
        out.append(f"The {'warmer' if now['T'] > was['T'] else 'cooler'} solution also {'expanded' if now['T'] > was['T'] else 'shrank'} slightly.")
    out.append("This is an estimate, because the app uses the same average density rule for every chemical.")
    return out


def _density(was, now):
    f0, f1, d = was["calc"]["frac"], now["calc"]["frac"], now["density_g_mL"] - was["density_g_mL"]
    if abs(d) < 5e-6:
        return ["**Density hardly changed.**"]
    out = [f"**Density {'rose' if d > 0 else 'fell'} from {was['density_g_mL']:.4f} to {now['density_g_mL']:.4f} g/mL.**",
           f"Dissolved material makes the solution heavier for its volume. Each kg of solution now holds {1000 * f1:.3g} g of it; before, it held {1000 * f0:.3g} g.",
           "The app adds about 0.00075 g/mL for each gram per kg."]
    dw = now["calc"]["rho_w"] - was["calc"]["rho_w"]
    if abs(dw) > 0.1 * abs(d):
        out.append(f"The water itself also became {'denser' if dw > 0 else 'less dense'} by {abs(dw):.4f} g/mL, because its temperature changed.")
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


def plain_name(n):
    """'sulfuric acid (98 wt%)' -> 'sulfuric acid', 'sodium molybdate dihydrate' -> 'sodium molybdate'."""
    n = re.sub(r"\s*\([^)]*\)", "", n)
    return re.sub(r"\s+(anhydrous|\w*hydrate)$", "", n).strip()


def explain(was, now, la, formula, scale):
    """{'pH': [paragraphs], 'kappa': ..., 'T', 'I', 'V', 'rho', 'table': rows} for the last addition."""
    led = ledger(was, now, la["brought"])
    what = "the saved solution" if la.get("solution") else plain_name(la["name"])
    ph = _ph(was, now, led, la, what, scale) + _ph_model(was, now)
    return {"pH": ph, "kappa": _kappa(was, now, what), "T": _temp(was, now, what), "I": _ionic(was, now, what), "V": _volume(was, now, la["brought"]),
            "rho": _density(was, now), "table": table(was, now), "ledger": led}


def text(lines):
    """Markdown for one explanation."""
    return "\n\n".join(l.replace("CO\u2082*", "CO\u2082\\*").replace("~", "\\~") for l in lines)


def co2_routes(was, now):
    """Where the H+ went when CO2 entered (or came from, when it left). Amounts in mol, positive when CO2 entered:
    dissolved CO2 that became HCO3- = free H+ gained + OH- used + CO3-2 used + H+ bonded by other systems."""
    led = ledger(was, now, {"acids": {}, "ions": {}})
    a, b = led["a"], led["b"]
    ch = lambda i: b.n.get(i, 0) - a.n.get(i, 0)
    co3 = ch("CO3-2") + sum(ch(p) for p in PAIRS)
    routes = {"free": led["dH"], "OH": -led["dOH"], "CO3": -co3}
    routes.update({k: v for k, v in led["took"].items() if k != CARB})
    return led, ch("HCO3-") + co3, routes


def _co2_ph(was, now, g, gas, scale):
    """The pH text after CO2 moved between the beaker and the air."""
    led, made, routes = co2_routes(was, now)
    p0, p1 = (r["ph_scales"][scale] if scale else r["pH"] for r in (was, now))
    p = p1 - p0
    n = 2 if abs(p) >= 0.02 else 3
    came = g > 0
    sign = 1 if came else -1
    way = RIGHT if came else LEFT
    out = [(f"**pH {'rose' if p > 0 else 'fell'} by {abs(p):.{n}f}, from {p0:.{n}f} to {p1:.{n}f}.** " if abs(p) >= 0.005 else f"**pH hardly changed. It is still {p1:.2f}.** ") + gas]
    total = sum(max(sign * v, 0) for v in routes.values())
    top = sorted((k for k in routes if sign * routes[k] > 0.15 * total), key=lambda k: -sign * routes[k])[:2]
    made = sign * made
    if made <= 0 or not top:
        return out + ["Almost none of it reacted, so the pH did not change noticeably."]
    side = "to the right" if came else "to the left"
    for m, k in enumerate(top):
        start = ("More dissolved CO\u2082" if came else "Less dissolved CO\u2082") + (" also" if m else "") + " shifts"
        if k == "free":
            out.append(f"{start} this equilibrium {side}, {'making' if came else 'using up'} equal amounts of HCO\u2083\u207b and H\u207a:  \n"
                       + _shift("CO\u2082*(aq) + H\u2082O \u21cc HCO\u2083\u207b + H\u207a", way) + "  \n"
                       + (CO2_STEPS + "." if came else _bond(CARB, "H2CO3", True) + "."))
        elif k == "OH":
            out.append(f"{start} this equilibrium {side}, which {'uses up' if came else 'releases'} OH\u207b:  \n"
                       + _shift("CO\u2082*(aq) + OH\u207b \u21cc HCO\u2083\u207b", way) + "  \n"
                       + ("In this net reaction OH\u207b ends up joined to the carbon by a covalent C\u2013O bond." if came else
                          "In this net reaction HCO\u2083\u207b breaks a C\u2013O bond and lets go of OH\u207b."))
        elif k == "CO3":
            out.append(f"{start} this equilibrium {side}, which {'uses up' if came else 'makes'} CO\u2083\u00b2\u207b:  \n"
                       + _shift("CO\u2082*(aq) + CO\u2083\u00b2\u207b + H\u2082O \u21cc 2 HCO\u2083\u207b", way) + "  \n"
                       + ("In this net reaction CO\u2082 joins with water and passes an H\u207a to CO\u2083\u00b2\u207b, which bonds with it (covalent O\u2013H)." if came else
                          "In this net reaction one HCO\u2083\u207b passes its H\u207a to another. The first becomes CO\u2083\u00b2\u207b, and the second becomes CO\u2082 and water."))
        else:
            x = reaction(led, k)
            out.append(f"{start} this equilibrium {side}:  \n" + _shift("CO\u2082*(aq) + H\u2082O \u21cc HCO\u2083\u207b + H\u207a", way)
                       + f"  \nThe {_name(k)} in the beaker {'bonds with' if came else 'supplies'} most of that H\u207a" + (f":  \n{_shift(x[0], RIGHT)}" if x else "."))
    if came:
        f = min(made / g, 1.0)
        out.append(f"{_cap(_pct(f))} of the CO\u2082 that came in became HCO\u2083\u207b." + (" The rest stayed as dissolved CO\u2082*." if f < 0.995 else ""))
    else:
        out.append(f"In all, {_num(made)} of CO\u2082 formed from HCO\u2083\u207b and CO\u2083\u00b2\u207b to replace part of what left. The rest was already dissolved as CO\u2082*." if made < 0.995 * -g else
                   "Nearly all of it formed from HCO\u2083\u207b and CO\u2083\u00b2\u207b.")
    if abs(p) >= 0.005:
        k = top[0]
        out.append({"free": "The added H\u207a lowers the pH." if came else "Using up H\u207a raises the pH.",
                    "OH": "With less OH\u207b, free H\u207a recombines less often, so it rises and pH falls." if came else "With more OH\u207b, free H\u207a recombines more often, so it falls and pH rises.",
                    "CO3": ("There is now more CO\u2082* for each HCO\u2083\u207b. In CO\u2082* + H\u2082O \u21cc HCO\u2083\u207b + H\u207a, that means more free H\u207a, so pH falls." if came else
                            "There is now less CO\u2082* for each HCO\u2083\u207b. In CO\u2082* + H\u2082O \u21cc HCO\u2083\u207b + H\u207a, that means less free H\u207a, so pH rises.")}.get(
                        k, f"The {_name(k)} acts as a buffer, so free H\u207a changes only by what is left over, and pH {'falls' if came else 'rises'}."))
    out.append("**Charge check:** " + {"free": "CO\u2082 has no charge. HCO\u2083\u207b and H\u207a form or disappear in equal amounts, so + and \u2212 stay equal.",
                                       "OH": "CO\u2082 has no charge. One OH\u207b is exchanged for one HCO\u2083\u207b, so + and \u2212 stay equal.",
                                       "CO3": "CO\u2082 has no charge. One CO\u2083\u00b2\u207b is exchanged for two HCO\u2083\u207b, so + and \u2212 stay equal."}.get(
                                           top[0], f"CO\u2082 has no charge. Each HCO\u2083\u207b that forms or disappears is matched by one H\u207a moving on or off the {_name(top[0])}."))
    return out


def other_change(key, was, now, temp_x, scale=None):
    """Why a number moved after heating, cooling or opening the lid. temp_x: the temperature explanation, or None."""
    dT = now["T"] - was["T"]
    d = {"pH": now["pH"] - was["pH"], "kappa": now["kappa_mScm"] - was["kappa_mScm"], "T": dT, "I": now["I"] - was["I"], "V": now["volume_mL"] - was["volume_mL"],
         "rho": now["density_g_mL"] - was["density_g_mL"]}[key]
    if abs(dT) > 0.005:
        hot = dT > 0
        if temp_x and key in ("pH", "kappa"):
            row = temp_x["rows"][0] if key == "pH" else temp_x["rows"][-1]
            t = [f"**{row[0]}: {row[1]} \u2192 {row[2]}.** {row[3]}"]
            if key == "pH":
                t += [(f"Splitting water absorbs heat, so {'warming' if hot else 'cooling'} pushes this equilibrium toward ").strip()
                      + (" H\u207a and OH\u207b:" if hot else " H\u2082O:") + f"  \n{_shift(WATER, RIGHT if hot else LEFT)}",
                      "H\u207a and OH\u207b always form or disappear in pairs, so this alone keeps the charges balanced. Other acids shift too, each according to whether losing H\u207a absorbs or releases heat."]
            return t
        return {"T": [f"**You {'heated' if hot else 'cooled'} the beaker** from {was['T']:.4g} to {now['T']:.4g} \u00b0C."],
                "V": [f"**{'Warm water expands' if hot else 'Cooling changes the volume of the water'}.** Nothing was added or lost."],
                "rho": [f"**The same mass now fills {'more' if d < 0 else 'less'} space,** because the temperature changed."],
                "I": ["**Ionic strength** moves only if acids, bases or ion pairs shift with temperature."]}.get(key, ["**The temperature change** moved this value."])
    s0, s1 = (Side(r["calc"], r["calc"]["w_kg"]) for r in (was, now))
    g = sum(s1.n.get(i, 0) for i in s1.sys.get(CARB, {})) - sum(s0.n.get(i, 0) for i in s0.sys.get(CARB, {}))
    gas = f"{_num(g)} of CO\u2082 {'came in from' if g > 0 else 'left to'} the air." if abs(g) > 1e-12 else "No CO\u2082 moved."
    if abs(g) <= 1e-12:
        return [f"**No change.** {gas}"]
    return {"pH": _co2_ph(was, now, g, gas, scale),
            "kappa": [f"**{gas}** That changes the amounts of H\u207a, OH\u207b, HCO\u2083\u207b and CO\u2083\u00b2\u207b, which carry current."],
            "I": [f"**{gas}** That changes the amounts of charged carbonate species."],
            "T": ["**No change.** The app ignores the small heat of CO\u2082 moving in or out."]}.get(key, [f"**Hardly any change.** {gas} Its mass is very small."])
