"""Streamlit front end. Run:  streamlit run app.py

Copyright (c) 2026-2027 KelEco LLC. All rights reserved."""
import importlib
import os
import sys
import threading

import pandas as pd
import streamlit as st


def reload_if_updated():
    """After a push, Streamlit can keep old copies of some modules beside new ones. If any module file changed, drop them all so that
    the imports below load one matching set. Returns a stamp of the present files."""
    here = os.path.dirname(os.path.abspath(__file__))
    files = sorted(f for f in os.listdir(here) if f.endswith(".py") and f != "app.py")
    stamp = tuple((f, os.stat(os.path.join(here, f)).st_mtime_ns, os.stat(os.path.join(here, f)).st_size) for f in files)
    lock = sys.__dict__.setdefault("_keleco_lock", threading.Lock())      # kept on sys, because this script runs again on every click
    with lock:
        if sys.__dict__.get("_keleco_stamp") != stamp:
            for f in files:
                sys.modules.pop(f[:-3], None)
            importlib.invalidate_caches()
            sys._keleco_stamp = stamp
    return stamp


CODE_STAMP = reload_if_updated()

from locker import Locker
from compounds import CompoundStore, CompoundError
from solver import Beaker, CAPACITY_mL, FILL_LIMIT_mL
import equations
from ui_svg import beaker_svg
from datetime import datetime
import time
from ui_svg import D as ANIM_SECONDS, D_SHORT as ANIM_SHORT
import structures
import temp_explain
import add_explain
import temp_graph
from references import REFERENCES, used
import air_co2
import co2_star
import ph_scales
import pss78
import datadir
import math
import safety
import backup
import checked_constants
from ppe_svg import beside, ppe_html
from solutions import SolutionStore, SolutionError

COPYRIGHT = "\u00a9 2026\u20132027 KelEco LLC. All rights reserved."
st.set_page_config(page_title="KelEco Equilibrium Beaker", layout="wide",
                   menu_items={"Get help": None, "Report a bug": None, "About": "**KelEco Equilibrium Beaker**\n\n" + COPYRIGHT})
# the change buttons are pills, the equation buttons are small symbols, and the host's GitHub and editing buttons are hidden
st.markdown("""<style>
[data-testid="stToolbarActions"]{display:none}
[class*="st-key-dx_"] button{background:#dbe7ff;border:1.5px solid #1d4ed8;color:#1d4ed8;border-radius:18px;padding:2px 8px;min-height:34px;white-space:nowrap}
[class*="st-key-dx_"] button>div>div:has([data-testid="stIconMaterial"]){display:none}
[class*="st-key-dx_"] button:hover,[class*="st-key-dx_"] button:focus{background:#1d4ed8;color:#fff;border-color:#1d4ed8}
[class*="st-key-dx_"] button p{font-size:15px;font-weight:700;white-space:nowrap}
[class*="st-key-eqb_"] button{border-radius:50%;padding:0;height:30px;min-height:30px;width:30px;min-width:30px}
[class*="st-key-eqb_"] button p,[class*="st-key-msg_"] button p{font-family:Georgia,serif;font-style:italic;font-size:18px;line-height:1}
@media (min-width:641px){[data-testid="stMetricValue"],[data-testid="stMetricValue"] *{font-size:clamp(1.25rem,2.9vw,2.25rem)!important}}
[data-testid="stMetricLabel"] *{white-space:normal!important;overflow:visible!important}
</style>""", unsafe_allow_html=True)

BADGE = {"good": "#2e7d32", "estimated": "#b26a00", "low": "#c62828", "unreliable": "#7b1fa2", "out of range": "#7b1fa2"}


def get_beaker():
    ss = st.session_state
    if "beaker" in ss and ss.get("code_stamp") != CODE_STAMP:          # the app was updated during this visit: its objects belong to the old code
        keep = ss.get("visit_dir")
        ss.clear()
        ss.visit_dir = keep
        st.toast("The app was just updated, so the beaker was emptied. Saved solutions and added chemicals are still here.", icon=":material/update:", duration="long")
    ss.code_stamp = CODE_STAMP
    if "beaker" not in ss:
        d = ss.get("visit_dir")
        if not (d and os.path.isdir(d)):
            d = datadir.session_dir()              # on the hosted app: a private folder for this visit
        ss.visit_dir = d
        loc = Locker(os.path.join(d, "locker.json"))
        ss.locker, ss.store = loc, CompoundStore(loc, os.path.join(d, "compounds.json"))
        import extra_chemicals
        extra_chemicals.install(loc, ss.store)
        checked_constants.apply(loc, ss.store)
        # the beaker starts empty: the user fills it first (no dry chemicals before there is water)
        ss.solstore = SolutionStore(os.path.join(d, "solutions.json"))
        ss.cleared = set()                     # chemicals whose hazard note was cleared this visit
        ss.pick_n = 0
        ss.beaker = Beaker(loc, ss.store)
    return ss.beaker


@st.dialog("Before you add this chemical", dismissible=False)
def hazard_dialog(name, formula, notes):
    st.markdown(f"**{name[0].upper() + name[1:]}** ({formula})")
    for lvl, _, text in notes:
        (st.error if lvl == "danger" else st.warning)(text)
    ppe = [p for p in safety.PPE if p in safety.BASE or any(p in extra for _, extra, _ in notes)]
    st.markdown("**Wear or use:** " + ", ".join(safety.PPE[p][0].lower() for p in ppe) + ".")
    st.caption(safety.DISCLAIMER)
    a, b = st.columns(2)
    if a.button("I understand", type="primary", width="stretch"):
        st.session_state.cleared.add(name)
        st.rerun()
    if b.button("Choose another", width="stretch"):
        st.session_state.pick_n += 1           # a new widget key empties the list selection
        st.rerun()


def structure_notes(name, zoom=1.0):
    """Drawing, bonding and what happens in water, for one chemical."""
    st.markdown(structures.html_for(name, zoom), unsafe_allow_html=True)
    for head, text in structures.bonding(name):
        st.markdown(f"**{head}.** {text}")
    st.markdown(f"**In water.** {structures.in_water(name)}")
    st.caption("Lines are bonds and dots are lone pairs of electrons. The drawings are flat, so they do not show the real 3D shape.")
    st.markdown("Learn more: " + " \u00b7 ".join(f"[{t}]({u})" for t, u in structures.links(name)))


@st.dialog("Structure and bonding", width="large")
def structure_dialog(name, formula):
    st.markdown(f"**{name[0].upper() + name[1:]}** ({formula})")
    structure_notes(name, 1.7)


def mute_temp():
    st.session_state.temp_msgs = not st.session_state.temp_mute


@st.dialog("Temperature change", width="large")
def temp_dialog(x):
    """Explains the last temperature change. Clears with the button, the X or a tap outside."""
    st.markdown(f"**{x['title']}**")
    st.markdown(temp_explain.markdown(x))
    st.checkbox("Don't show temperature messages again", key="temp_mute", on_change=mute_temp,
                help="You can turn them back on under the hot plate temperature.")
    cols = st.columns(3)
    if cols[0].button("Got it", type="primary", width="stretch"):
        st.rerun()
    for col, lab, nd in ((cols[1], "pKa equation", "pka"), (cols[2], "Conductivity equation", "conductivity")):
        if nd in x["nodes"] and col.button(f"\u0192 {lab}", key=f"tx_{nd}", width="stretch"):
            st.session_state.eq_focus, st.session_state.eq_from = nd, "value"
            st.rerun()


def show_equation(N, node, key):
    """Equation panel with a close button."""
    with st.container(border=True):
        h1, h2 = st.columns([4, 1])
        h1.markdown(f"**{N[node]['name']}**")
        if h2.button("Close", key=key):
            st.session_state.eq_focus = None
            st.rerun()
        st.markdown(equations.to_html(N, [node], True), unsafe_allow_html=True)


# which equation explains which table column / metric
COLUMN_NODE = {"charge": "charge_balance", "mol/L": "conc", "mass conc. (mg/L)": "conc", "activity coeff.": "gamma"}
PH_HELP = ("pH is defined from the activity of H\u207a, using mol per kg of water: pH = \u2212log\u2081\u2080(m \u00d7 \u03b3). Mol/kg does not change when the "
           "solution warms and expands, and the activity models are fitted in it. Working in mol/L, with the activity coefficient converted to match, "
           "changes pH by only about 0.001 at 25 \u00b0C.")
SCALE_HELP = ("Total is the standard scale in oceanography: free H\u207a plus H\u207a held by sulfate. Seawater also counts H\u207a held by fluoride. Free counts only free "
              "H\u207a. H\u207a activity multiplies free H\u207a by the model's activity coefficient, so it depends on the model. "
              "These are four ways to report the same solution.")
MODEL_HELP = ("How the app corrects for ions affecting each other. Automatic uses Davies in dilute solutions, Pitzer when published constants cover the main "
              "ions, and SIT otherwise. It chooses again after every addition. Pick a model to keep it fixed.")
SEALED, OPEN = "Sealed", "Open to air"
METRIC_NODE = {"pH": "pH", "kappa": "conductivity", "T": "temperature", "I": "ionic_strength", "V": "density", "rho": "density"}


def fmt_mg(x):
    """mg/L with 4 significant figures, plain digits in the everyday range."""
    if x != x:
        return "\u2014"
    if x == 0 or not 1e-3 <= abs(x) < 1e7:
        return f"{x:.3g}"
    return f"{x:,.{max(0, 3 - math.floor(math.log10(abs(x))))}f}"


def node_for_cell(species, column, N):
    if column == "species":
        return {"H+": "pH", "OH-": "kw", "H2CO3": "co2_star"}.get(species) or ("mass_action" if "mass_action" in N else "charge_balance")
    if column == "mol/kg water":
        return "mass_action" if "mass_action" in N else "charge_balance"
    return COLUMN_NODE.get(column)


def scale_for(r):
    """pH scale on display: chosen by the visitor for seawater, activity for everything else."""
    if (r.get("fill") or {}).get("S", 0) > 0:
        return st.session_state.get("ph_scale") or "Total"
    return ph_scales.ACTIVITY


def last_addition(b, r):
    """The explanation of the last chemical addition, or None once something else has happened (undo, reset, lid, temperature)."""
    prev, la = st.session_state.get("prev_result"), b.last_add
    if not (prev and la and la.get("brought") and not b.last_change and st.session_state.get("prev_for") == la["id"]):
        return None
    try:
        x = add_explain.explain(prev, r, la, store_formula(la), scale_for(r))
    except Exception:                                      # an explanation must never stop the results from showing
        return None
    return {**x, "res": prev, "label": f"from adding {add_explain.pretty(store_formula(la))}"}


def change_size(f, spec, was, now):
    """A change as text. Changes too small for the usual decimals but large for the value keep two significant figures."""
    d = f(now) - f(was)
    if abs(d) >= 100:
        spec = "+.0f"                             # three figures are enough, and keep the button narrow
    elif abs(d) >= 10 and spec == "+.3f":
        spec = "+.1f"
    if float(f"{d:{spec}}"):
        return f"{d:{spec}}".replace("-", "\u2212")
    return f"{d:+.2g}".replace("-", "\u2212") if abs(d) > 0.01 * max(abs(f(now)), abs(f(was))) else "0"


def store_formula(la):
    return la["name"] if la.get("solution") else st.session_state.store.get(la["name"])["formula"]


def reacted(x):
    """What reacted? : every species whose amount changed."""
    rows = x["table"]
    if not rows:
        st.write("No species changed by a noticeable amount.")
        return
    st.markdown("\n".join(["| Species | Before | After | |", "| --- | --- | --- | --- |"] + [add_explain.text([f"| {n} | {a} | {z} | {w} |"]) for n, a, z, w in rows[:16]]))
    st.caption("Amounts in the whole beaker, largest change first. These include what you added.")


def switch_note(b, r):
    """A message when the last addition made the app change activity model, with the part of the pH change that comes from the switch."""
    prev, la = st.session_state.get("prev_result"), b.last_add
    if not (prev and la and r["auto"] and prev.get("auto") and st.session_state.get("prev_for") == la["id"] and prev["model"] != r["model"]):
        return None
    if not prev["adds"] and prev["fill"]["S"] == 0:
        return None                                        # plain water: nothing to compare
    try:
        old, sc = b._solve(b.water_g / 1000.0, prev["model"]), scale_for(r)
        now = r["ph_scales"][sc]
        d = now - ph_scales.scales(old["pH"], old["molality"], b.mass_fraction_dissolved())[sc]
        part = f"With {prev['model']}, the pH would read {now - d:.2f} instead of {now:.2f}. That difference of {abs(d):.2f} comes from the change of model, not from the chemistry."
    except RuntimeError:
        part = "The earlier model cannot solve this mixture."
    return {"key": "switch", "level": "info", "title": f"Model changed from {prev['model']} to {r['model']}",
            "text": f"This happened because {r['why']}. {part}", "node": "gamma"}


def set_heat(b):
    """The temperature box on the hot plate changed."""
    T = st.session_state.heat_T
    if T is not None and abs(T - b.T) > 0.004:
        try:
            step = abs(T - b.T)
            b.set_temperature(T)
            st.session_state.temp_show = step >= temp_explain.POPUP_MIN and st.session_state.get("temp_msgs", True)
            st.session_state.plate_error = None
        except (ValueError, RuntimeError) as e:
            st.session_state.plate_error = str(e)


def set_lid(b):
    """The Sealed / Open switch or the air CO2 box changed."""
    try:
        b.set_air(st.session_state.lid == OPEN, st.session_state.get("air_ppm"))
        st.session_state.plate_error = None
    except (ValueError, RuntimeError) as e:
        st.session_state.plate_error = str(e)


def plate_controls(b):
    """Hot plate temperature and lid, under the beaker. The boxes always show the beaker's own state, so Undo moves them too."""
    st.session_state.heat_T = round(b.T, 2)
    st.number_input("Hot plate temperature (\u00b0C)", min(0.0, float(math.floor(b.T))), max(50.0, float(math.ceil(b.T))), step=1.0, format="%.2f", key="heat_T", on_change=set_heat, args=(b,),
                    help="Heats or cools the whole solution to this temperature. Type a value, or use the buttons to change it by 1 \u00b0C. Undo last reverses it.")
    st.session_state.explain_temp = st.session_state.get("temp_msgs", True)
    st.toggle("Explain temperature changes", key="explain_temp", on_change=lambda: st.session_state.update(temp_msgs=st.session_state.explain_temp),
              help=f"Opens a short explanation after a change of {temp_explain.POPUP_MIN:.0f} \u00b0C or more. The latest one is always kept under About these numbers.")
    st.session_state.lid = OPEN if b.open_air else SEALED
    st.segmented_control("Beaker", [SEALED, OPEN], required=True, key="lid", on_change=set_lid, args=(b,),
                         help="Sealed: no CO\u2082 moves in or out. Open to air: dissolved CO\u2082 is matched to the air after every change, which would take hours to days in a real beaker.")
    if b.open_air:
        st.session_state.air_ppm = float(b.air_ppm)
        st.number_input("CO\u2082 in the air above the beaker (ppm)", 100.0, 10000.0, step=5.0, key="air_ppm", on_change=set_lid, args=(b,))
    if st.session_state.get("plate_error"):
        st.error(st.session_state.pop("plate_error"))


def run_add(b, fn):
    """Run an addition: keep the old table on screen until the animation ends, then refresh."""
    try:
        try:
            st.session_state.prev_result = b.result() if b.water_g > 0 else None
        except Exception:
            st.session_state.prev_result = None
        st.session_state.prev_log = list(b.log)
        fn()
        st.session_state.prev_for = b._anim_id
        st.rerun()
    except ValueError as e:
        st.error(str(e))


@st.dialog("Caution: this addition gives off heat")
def heat_dialog(b, fn, note, label):
    st.markdown(f"**{label}**")
    (st.error if note["level"] == "danger" else st.warning)(f"**{note['title']}.**", icon=":material/warning:")
    st.markdown("\n".join(f"- {x}" for x in note["lines"]))
    st.caption("To follow this in the app, add a smaller amount, then set the hot plate back to the starting temperature before the next one. " + safety.DISCLAIMER)
    x, y = st.columns(2)
    if x.button("Add anyway", type="primary", width="stretch"):
        run_add(b, lambda: fn(b))
    if y.button("Cancel", width="stretch"):
        st.rerun()


def add_with_care(b, fn, label, kind):
    """Add at once, or show the heat caution first when the addition would warm the beaker strongly. fn(beaker) makes the addition."""
    try:
        note = safety.heat_note(b.T, b.preview(fn), kind)
    except (ValueError, RuntimeError):
        note = None                              # run_add reports what is wrong with the addition
    if note:
        heat_dialog(b, fn, note, label)
    else:
        run_add(b, lambda: fn(b))


def main():
    b = get_beaker()
    store, locker = st.session_state.store, st.session_state.locker
    solstore = st.session_state.solstore
    st.title("KelEco Equilibrium Beaker")
    st.caption("Research and teaching tool. Check the confidence label and the messages under the beaker with every result.")

    # ---------------------------------------------------------------- sidebar: fill
    with st.sidebar:
        st.header("1. Fill the beaker")
        T = st.number_input("Starting temperature (°C)", 0.0, 50.0, float(b.T0), 0.5, disabled=b.has_additions,
                            help="Everything you add starts at this temperature. It is locked once additions begin; use Reset to change it.")
        kind = st.radio("Starting solution", ["Deionized water", "Natural seawater", "Artificial seawater (major salts only)"],
                        help="Natural seawater has all 11 major ions and starts in equilibrium with the air. The artificial version has only Na, K, Mg, Ca, Cl and SO\u2084.")
        vol = st.number_input("Volume (mL)", 10.0, FILL_LIMIT_mL, 1000.0, 10.0)
        S, ppm = 0.0, None
        if kind != "Deionized water":
            mode = st.radio("Set by", ["Salinity", "Conductivity"], horizontal=True)
            if mode == "Salinity":
                S = st.number_input("Practical salinity (0\u201340)", 0.0, 40.0, 35.0, 0.5, format="%.2f", help="Type any value, or use the buttons to change it by 0.5.")
            else:
                c = st.number_input("Conductivity at the temperature above (mS/cm)", 0.0,
                              float(round(pss78.conductivity(40.0, T), 2)), float(round(pss78.conductivity(35.0, T), 2)), 0.5, format="%.2f",
                              help="Type any value, or use the buttons to change it by 0.5. The highest value allowed is the conductivity at salinity 40.")
                S = pss78.salinity(c, T) if c > 0 else 0.0
                S = min(max(S, 0.0), 40.0)
            if kind == "Natural seawater":
                ppm = st.number_input("CO\u2082 in the air (ppm)", 100.0, 10000.0, air_co2.AIR_PPM, 5.0,
                                      help="Outdoor air averaged about 425 ppm in 2026. Indoor air is often higher, which lowers the pH.")
            st.write(f"Salinity {S:.2f}  →  {pss78.conductivity(S, T):.3f} mS/cm (PSS-78)")
        show_anim = st.checkbox("Show animations", value=True)
        if st.button("Fill beaker", type="primary", width='stretch'):
            try:
                st.session_state.prev_result = None
                b.fill({"Deionized water": "DI", "Natural seawater": "natural"}.get(kind, "seawater"), vol, S, T_C=T, co2_ppm=ppm)
                st.rerun()
            except ValueError as e:
                st.error(str(e))
        st.divider()
        st.header("2. Add a chemical")
        q = st.text_input("Search by name, formula or common name")
        names = store.search(q) if q else store.names()
        by_kind = {"acid": "Acids", "base": "Bases", "salt": "Salts"}
        names = sorted(names, key=lambda n: (store.get(n)["kind"], n))
        if q and not names:
            sug = store.suggest(q)
            st.warning("No match. " + (("Did you mean: " + "; ".join(sug) + "?") if sug else "Add it in the locker section below."))
        pick = st.selectbox("Chemical", names, format_func=lambda n: f"{store.get(n)['formula']}  —  {n}",
                            index=None, placeholder="Choose a chemical", key=f"pick_{st.session_state.pick_n}") if names else None
        c = store.get(pick) if pick else None
        notes = [h for h in safety.chemical_hazards(pick, store) if h[0] != "info"] if pick else []
        blocked = bool(notes) and pick not in st.session_state.cleared
        if blocked:
            hazard_dialog(pick, c["formula"], notes)
        if pick:
            f = c["formula"]
            st.markdown(f"**Molecular weight: {store.masses(pick)[0]:.2f} g/mol**")
            st.caption(structures.mass_steps(f))
            if pick in structures.MADE_OF and structures.check(pick, f):
                with st.expander("Structure and bonding"):
                    if st.button("Larger view", key="struct_big", width="stretch"):
                        structure_dialog(pick, f)
                    structure_notes(pick)
        by = st.radio("Amount by", ["Mass (g)", "Volume (mL)"], horizontal=True)
        molarity = None
        if by == "Mass (g)":
            amt = st.number_input("Mass (g)", 0.0, 5000.0, 1.0, 0.1, format="%.3f")
        else:
            amt = st.number_input("Volume (mL)", 0.0, 1500.0, 1.0, 0.1, format="%.3f", key="add_mL")
            opts = ["Stock solution of known molarity"] + (["Concentrated reagent as supplied"] if c and c.get("density") else [])
            form = st.radio("The liquid is", opts[::-1] if len(opts) > 1 else opts)
            if form.startswith("Stock"):
                molarity = st.number_input("Stock molarity (mol/L of the formula)", 0.0001, 50.0, 1.0, 0.1, format="%.4f")
        c1, c2 = st.columns(2)
        empty = b.water_g <= 0
        if empty:
            st.caption("The beaker is empty. Fill it (step 1) before adding chemicals.")
        if c1.button("Add & mix", type="primary", disabled=pick is None or empty or blocked, width="stretch"):
            if by == "Mass (g)":
                add_with_care(b, lambda k: k.add(pick, amt), f"{amt:g} g of {pick}", c["kind"])
            else:
                add_with_care(b, lambda k: k.add_volume(pick, amt, molarity), f"{amt:g} mL of {pick}" + (f", {molarity:g} mol/L" if molarity else ""), c["kind"])
        if c2.button("Undo last", width="stretch", disabled=not b._history):
            b.undo()
            st.rerun()
        st.divider()
        if st.button("Reset: empty the beaker", width="stretch"):
            b.reset()
            b.T0 = b.T = float(T)          # the starting temperature is unlocked again
            st.session_state.prev_result = None
            st.session_state.eq_focus = None
            st.rerun()
        if pick:
            dens = f"; density {c['density']:g} g/mL" if c.get("density") else ""
            st.caption(f"{by_kind.get(c['kind'], c['kind'])}; assay {c['assay']*100:g}%{dens}. {c['note']}")
        st.divider()
        st.header("3. Solution locker")
        with st.expander("Save or reuse a named solution"):
            st.caption("Saves the beaker's recipe and composition under a name. " + ("Only you can see what you save, and it lasts for this visit. "
                       "Download the backup file below to keep it." if datadir.is_private() else "It stays on this device."))
            sname = st.text_input("Name for the current solution", key="sol_name")
            snotes = st.text_area("Notes (optional)", key="sol_notes", height=70)
            sover = st.checkbox("Overwrite if the name exists", key="sol_over")
            if st.button("Save current solution", width="stretch", disabled=b.water_g <= 0):
                try:
                    solstore.save_from_beaker(sname, snotes, b, b.result(), overwrite=sover)
                    st.success(f"Saved '{sname.strip()}'.")
                except (SolutionError, ValueError) as e:
                    st.error(str(e))
            st.markdown("---")
            sq = st.text_input("Search saved solutions", key="sol_q")
            found = solstore.search(sq) if sq else solstore.names()
            if not solstore.names():
                st.info("No saved solutions yet.")
            elif not found:
                st.warning("No saved solution matches.")
            else:
                spick = st.selectbox("Saved solution", found, key="sol_pick")
                sol = solstore.get(spick)
                snap = sol["snapshot"]
                st.caption(f"{sol.get('notes') or 'No notes.'}  \nWhen saved: pH {snap['pH']:.2f} (H\u207a activity), I = {snap['I']:.3g} mol/kg, "
                           f"{snap['kappa_mScm']:.3g} mS/cm, {snap['T']:.1f} \u00b0C, {snap['volume_mL']:.0f} mL "
                           f"({snap['model']}, {snap['confidence']}). Recipe: {len(sol['recipe'])} additions.")
                sv = st.number_input("Volume to add as a reagent (mL)", 0.0, 1500.0, 10.0, 1.0, key="sol_vol")
                if st.button("Add as reagent", width="stretch", disabled=b.water_g <= 0, key="sol_add"):
                    add_with_care(b, lambda k: k.add_solution(sol, sv), f"{sv:g} mL of the saved solution {spick}", "solution")
                if st.button("Load recipe", width="stretch", key="sol_load",
                             help="Replaces the beaker contents with this solution's recipe, step by step."):
                    try:
                        b.replay(sol, solstore)
                        st.rerun()
                    except (SolutionError, ValueError, KeyError) as e:
                        st.error(f"Could not rebuild this recipe: {e}")
                if st.button("Delete saved solution", width="stretch", key="sol_del"):
                    solstore.delete(spick)
                    st.rerun()
                st.caption("As a reagent, only the totals are used: the speciation is re-solved in the new beaker. The reagent is "
                           "taken to be at the starting temperature and no heat of mixing is included.")
            st.markdown("---")
            st.markdown("**Backup file**")
            st.caption("Holds your saved solutions and any chemicals you added.")
            if sys.platform == "emscripten":
                st.code(backup.dump(store, solstore), language=None, height=120)
            else:
                st.download_button("Download backup", backup.dump(store, solstore), file_name=f"equilibrium_backup_{datetime.now():%Y%m%d}.json",
                                   mime="application/json", width="stretch")
            up = st.file_uploader("Restore from a backup", type="json", key="bk_up")
            if up is not None and st.button("Restore", width="stretch"):
                try:
                    added, skipped = backup.restore(up.getvalue().decode("utf-8"), store, solstore)
                    st.session_state.bk_note = (f"Restored {len(added)} item(s)." + (" Skipped: " + "; ".join(skipped) + "." if skipped else ""))
                    st.rerun()
                except (ValueError, UnicodeDecodeError) as e:
                    st.error(str(e))
            if st.session_state.get("bk_note"):
                st.success(st.session_state.pop("bk_note"))

    # ---------------------------------------------------------------- main: three matching rows
    la = b.last_add
    anim = la if (show_anim and la and la["id"] != st.session_state.get("anim_done")) else None
    filling = bool(anim and anim["kind"] == "fill")
    delay = filling or bool(anim and anim["kind"] in ("solid", "liquid") and st.session_state.get("prev_result"))
    if la:
        st.session_state.anim_done = la["id"]          # play each addition's animation once
    r = None
    b.model_choice = {"Automatic": "auto"}.get(st.session_state.get("model_sel") or "Automatic", st.session_state.get("model_sel"))
    if b.water_g > 0:
        try:
            r = None if filling else st.session_state.prev_result if delay else b.result()
        except Exception as e:
            st.error(f"Could not solve this composition: {e}")
    comp = None
    if r and not delay:
        note = switch_note(b, r)
        if note:
            r["messages"] = [note] + r["messages"]
        if st.session_state.get("model_cmp"):
            comp = b.compare()
            r["uses"], r["methods"] = used(r, b, [v["core"] for v in comp.values() if "core" in v])
    N, roots = equations.build_tree(r) if r else ({}, [])
    temp_x = None
    if r and not delay and b.last_change and abs(b.last_change["res"]["T"] - r["T"]) > 0.004:
        temp_x = {**temp_explain.explain(b.last_change["res"], r, scale_for(r)), "nodes": set(N)}
    WIDTHS = [2, 3]

    # row 1: beaker | headline numbers
    left, right = st.columns(WIDTHS)
    with left:
        svg = beaker_svg(b.volume_mL(), (b.fill_info or {}).get("S", 0.0), b.T, b.T_ref, CAPACITY_mL, anim, stirring=b.water_g > 0, sealed=not b.open_air)
        sa = safety.assess(r, b, store) if r and not delay else None
        if sa:
            st.session_state.signs = ppe_html(sa)
        elif b.water_g <= 0 or filling:
            st.session_state.signs = ""
        st.markdown(beside(st.session_state.get("signs", ""), svg), unsafe_allow_html=True)      # the old signs stay until an addition has finished
        if b.water_g > 0:
            plate_controls(b)
    with right:
        if b.water_g <= 0:
            st.info("The beaker is empty. Use step 1 in the sidebar to fill it with deionized water or seawater; the results appear here once there is a solution.")
        if filling:
            st.info("Filling the beaker\u2026 the results appear when the pour is finished.")
        if r:
            if delay:
                st.info("Adding and mixing\u2026 the results update when the addition is finished.")
            color = BADGE.get(r["confidence"], "#555")
            st.markdown(f"<span style='background:{color};color:white;padding:3px 10px;border-radius:10px'>"
                        f"{r['model']} model \u00b7 confidence: {r['confidence']}</span> &nbsp; {r['conf_note']}", unsafe_allow_html=True)
            ocean = (r.get("fill") or {}).get("S", 0) > 0
            if ocean:
                st.segmented_control("pH scale", ph_scales.SCALES, default="Total", required=True, key="ph_scale", help=SCALE_HELP)
            scale = scale_for(r)
            m1, m2, m3 = st.columns(3)
            m4, m5, m6 = st.columns(3)
            added = None if delay else last_addition(b, r)
            change = b.last_change or added
            was = change["res"] if change and not delay else None
            tag = dict(delta_color="off", delta_arrow="off")
            m1.metric(ph_scales.LABEL[scale], f"{r['ph_scales'][scale]:.2f}", help=SCALE_HELP if ocean else PH_HELP)
            unit, k = ("mS/cm", 1) if r["kappa_mScm"] >= 0.01 else ("\u00b5S/cm", 1000)
            m2.metric(f"Conductivity ({unit})", f"{r['kappa_mScm'] * k:{'.3f' if k == 1 else '.2f'}}", **tag)
            m3.metric("Temperature (\u00b0C)", f"{r['T']:.2f}", delta=None if was or not len(r["adds"]) > r["heat_from"] else f"{r['dT_total']:+.2f} from mixing", **tag)
            m4.metric("Ionic str. (mol/kg)", f"{r['I']:.4g}", **tag)
            m5.metric("Volume (mL)", f"{r['volume_mL']:.0f}", **tag)
            m6.metric("Density (g/mL)", f"{r['density_g_mL']:.4f}", **tag)
            shown = {"pH": (lambda x: x["ph_scales"][scale], "+.2f"), "kappa": (lambda x: x["kappa_mScm"] * k, "+.3f"), "T": (lambda x: x["T"], "+.2f"),
                     "I": (lambda x: x["I"], "+.4f"), "V": (lambda x: x["volume_mL"], "+.1f"), "rho": (lambda x: x["density_g_mL"], "+.4f")}
            for col, key in ((m1, "pH"), (m2, "kappa"), (m3, "T"), (m4, "I"), (m5, "V"), (m6, "rho")):
                with col.container(horizontal=True, gap=6, wrap=True, vertical_alignment="center"):
                    if was:
                        with st.popover(f"\u0394 {change_size(*shown[key], was, r)}", key=f"dx_{key}"):
                            st.markdown(add_explain.text(added[key] if added else add_explain.other_change(key, was, r, temp_x, scale)))
                            if key == "pH":
                                st.caption("Free H\u207a means H\u207a that is attached only to water molecules (H\u2083O\u207a).")
                    if st.button("\u0192", key=f"eqb_{key}", help="Show the equation behind this value"):
                        st.session_state.eq_focus, st.session_state.eq_from = ph_scales.NODE[scale] if key == "pH" else METRIC_NODE[key], "value"
            if was:
                st.caption(f"\u0394 is the change {change['label']}. Tap it to see why.")
            if added:
                with st.popover("What reacted?"):
                    reacted(added)
            extra = [f"Ionic strength per litre of solution: {r['I_molar']:.4g} mol/L."]
            if ocean:
                extra.insert(0, "The same solution on the other pH scales: " + ", ".join(f"{k} {v:.2f}" for k, v in r["ph_scales"].items() if k != scale) + ".")
            elif r.get("pH_total") is not None:
                extra.insert(0, f"pH on the total scale (includes HSO\u2084\u207b): {r['pH_total']:.2f}.")
            if extra:
                st.caption(" ".join(extra))
            temp_graph.show(b, r, scale)
            st.segmented_control("Activity model", ["Automatic", "Pitzer", "SIT", "Davies"], default="Automatic", required=True, key="model_sel", help=MODEL_HELP)
            st.toggle("Compare the three models", key="model_cmp")
            if comp:
                ions = [x["species"] for x in r["species"] if x["charge"] != 0][:4]
                ions += [] if "H+" in ions else ["H+"]
                st.dataframe(pd.DataFrame([{"model": k + (" (in use)" if k == r["model"] else ""), **(
                    {ph_scales.LABEL[scale] if ocean else "pH": f"{v['ph_scales'][scale]:.3f}", "confidence": v["confidence"], **{f"\u03b3 {i}": f"{v['gamma'].get(i, 1):.3f}" for i in ions}} if "pH" in v
                    else {ph_scales.LABEL[scale] if ocean else "pH": "did not solve"})} for k, v in comp.items()]), hide_index=True, width="stretch")
                st.caption("\u03b3 is the activity coefficient: effective concentration divided by actual concentration.")

    if r:
        # row 2: protective equipment | species
        left, right = st.columns(WIDTHS)
        with right:
            focus_slot = st.container()
            st.subheader("Species")
            st.caption("Click a value to see its equation. Mass concentration is for the whole ion: phosphate is as PO\u2084, not as P."
                       + (" CaCO3\u2070(aq) and MgCO3\u2070(aq) are dissolved ion pairs, not solids." if any(x["species"] in ("CaCO3", "MgCO3") for x in r["species"]) else ""))
            df = pd.DataFrame(r["species"]).assign(species=[equations.show_id(x["species"]) for x in r["species"]])
            ev = st.dataframe(df.style.format({"mol/L": "{:.4g}", "mol/kg water": "{:.4g}", "mass conc. (mg/L)": fmt_mg, "activity coeff.": "{:.3f}"}),
                              hide_index=True, width='stretch', on_select="rerun", selection_mode="single-cell", key="species_tbl",
                              column_config={"species": st.column_config.Column(width=96), "charge": st.column_config.Column(width=58),
                                             "mol/L": st.column_config.Column(width=82), "mol/kg water": st.column_config.Column(width=94),
                                             "mass conc. (mg/L)": st.column_config.Column("mg/L", width=84, help="Mass concentration of the whole ion")})     # fits CaCO3\u2070(aq) and MgCO3\u2070(aq)
            try:
                cells = list(ev.selection.cells) if ev is not None else []
            except Exception:
                cells = []
            cell = tuple(cells[0]) if cells else None
            if cell != st.session_state.get("last_cell"):
                st.session_state.last_cell = cell
                if cell is not None and cell[0] < len(df):
                    node = node_for_cell(r["species"][cell[0]]["species"], cell[1], N)
                    if node:
                        st.session_state.eq_focus, st.session_state.eq_from = node, "value"
            sat = r.get("saturation")
            if sat:
                om = sat["omega"]
                with st.expander(f"CaCO\u2083 saturation (\u03a9): calcite {om['calcite']:.3g}, aragonite {om['aragonite']:.3g}"):
                    st.dataframe(pd.DataFrame([{"mineral": k, "\u03a9": f"{v:.3g}", "the solid": "could form" if v > 1.02 else "would dissolve" if v < 0.98 else "is in balance"} for k, v in om.items()]),
                                 hide_index=True, width="stretch")
                    st.caption("The app never forms or removes a solid. Even well above 1, normal seawater stays clear because crystals are very slow to start.")
                    if st.button("\u0192", key="eqb_sat", help="Show the equation"):
                        st.session_state.eq_focus, st.session_state.eq_from = "saturation", "value"
            star = co2_star.parts(r)
            if star:
                with st.expander("CO\u2082* components: CO\u2082(aq) and H\u2082CO\u2083"):
                    st.dataframe(pd.DataFrame(star["rows"]).style.format({"share of CO2*": "{:.2%}", "mol/L": "{:.4g}", "mol/kg water": "{:.4g}",
                                 "mass conc. (mg/L)": "{:.4g}"}), hide_index=True, width="stretch")
                    st.caption("These two add up to the CO2*(aq) row above, so do not count them again. The split does not affect the pH.")
                    if st.button("\u0192", key="eqb_star", help="Show the equation"):
                        st.session_state.eq_focus, st.session_state.eq_from = "co2_star", "value"
        with left:
            st.subheader("Warnings and Messages")
            if delay:
                st.caption("Updating\u2026")
            else:
                for i in sa["items"]:                      # hazards of the mixture itself, which no single chemical's note covers
                    if i["key"].startswith("ox_"):
                        (st.error if i["level"] == "danger" else st.warning)(f"**{i['title']}.** {i['text']}", icon=":material/warning:")
                if sa["ppe"]:
                    st.markdown("The signs beside the beaker show what to wear or use.")
                    st.caption("Tap or point at a sign for the hazard." + (" A red ring marks a serious one." if sa["level"] == "danger" else ""))
                else:
                    st.markdown("No specific hazard is flagged for this mixture. Eye protection is still good practice.")
                for i in sa["items"]:
                    if not i["ppe"]:
                        st.caption(f"{i['title']}: {i['text']}")

        # row 3: messages | equations
        left, right = st.columns(WIDTHS)
        with left:
            if not delay:
                st.markdown("**About these numbers**")
                if temp_x:
                    if st.button(temp_x["title"], icon=":material/thermostat:", key="temp_open", width="stretch", help="Shows the explanation of the last temperature change again."):
                        st.session_state.temp_show, st.session_state.temp_now = True, True
                if not r["messages"]:
                    st.markdown("Nothing to flag for this mixture.")
                for m in r["messages"]:
                    with st.expander(m["title"], icon=":material/warning:" if m["level"] == "warning" else ":material/info:"):
                        st.markdown(m["text"])
                        if m["node"] in N and st.button("\u0192", help="Show the equation", key=f"msg_{m['key']}"):
                            st.session_state.eq_focus, st.session_state.eq_from = m["node"], "message"
        with right:
            msg_slot = st.container()
            st.subheader("Equations used")
            st.caption("Simplest first. Indented equations feed the one above them. Hover over \u24d8 for what each one is for, with Wikipedia links. "
                       "Click a title to open or close it.")
            open_all = st.checkbox("Expand all equations", value=False)
            st.markdown(equations.to_html(N, roots, open_all), unsafe_allow_html=True)
            with st.expander("References used for this result"):
                st.caption("Only sources that supplied an equation or a number for this solution" + (", for all three models shown." if comp else "."))
                for k, what in r["uses"]:
                    ref = REFERENCES[k]
                    doi = f" https://doi.org/{ref['doi']}" if ref["doi"] else ""
                    st.markdown(f"**[{k}]** {ref['cite']}{doi}  \n*Supplied:* " + "; ".join(what).replace("+", "\\+").replace("*", "\\*") + ".")
                st.markdown("**Methods written for this app**")
                for name, text in r["methods"]:
                    st.markdown(f"**{name}.** {text}")
        focus = st.session_state.get("eq_focus")
        if focus in N:
            with (msg_slot if st.session_state.get("eq_from") == "message" else focus_slot):
                show_equation(N, focus, "eq_close")

    # ---------------------------------------------------------------- downloads and history
    with st.container():
        if r:
            stamp = datetime.now().strftime("%Y%m%d_%H%M")
            if sys.platform == "emscripten":
                # the browser version cannot start file downloads: show the text with a copy button instead
                with st.expander("Copy results (text) and species table (CSV)"):
                    st.caption("Use the copy icon at the top right of each box.")
                    st.code(equations.report_text(r, b, REFERENCES), language=None)
                    st.code(df.to_csv(index=False), language=None)
            else:
                d1, d2 = st.columns(2)
                d1.download_button("Download results (.txt)", equations.report_text(r, b, REFERENCES),
                                   file_name=f"equilibrium_results_{stamp}.txt", mime="text/plain", width="stretch")
                d2.download_button("Download species table (.csv)", df.to_csv(index=False),
                                   file_name=f"equilibrium_species_{stamp}.csv", mime="text/csv", width="stretch")
        with st.expander("What has been added"):
            for line in (st.session_state.get("prev_log", b.log) if delay else b.log):
                st.write("• " + line)

    # ---------------------------------------------------------------- lower panels
    with st.expander("Where every constant comes from"):
        rows = checked_constants.table(locker, store)
        ok = sum(x["checked"] == "yes" for x in rows)
        st.markdown(f"**{ok} of {len(rows)}** constants were compared with a published table. The rest were entered from memory and still need checking. "
                    "This covers the whole app; the references above list only what this solution used.")
        st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    with st.expander("Chemical locker: add a chemical or ion"):
        st.caption("A source is required. New entries count as not yet checked.")
        with st.form("addion"):
            st.markdown("**New ion**")
            a, c_, d = st.columns(3)
            iid, ichg, ilam = a.text_input("Ion id (e.g. Li+)"), c_.number_input("Charge", -4, 4, 1), d.number_input("λ0 (S cm²/mol)", 0.0, 500.0, 0.0)
            isrc = st.text_input("Source", key="isrc")
            if st.form_submit_button("Add ion"):
                try:
                    store.add_ion(iid, ichg, ilam, isrc); store.data["ions"][iid]["user"] = True; store.save(); st.success("Added.")
                except (CompoundError, ValueError) as e:
                    st.error(str(e))
        with st.form("addcomp"):
            st.markdown("**New compound**")
            n, f, k = st.text_input("Name"), st.text_input("Formula (hydrate as MgCl2·6H2O)"), st.selectbox("Kind", ["acid", "base", "salt"])
            assay = st.number_input("Assay (fraction, 1 = pure)", 0.01, 1.0, 1.0, 0.01)
            acids = st.multiselect("Acid systems it belongs to (locker)", list(locker.data["acids"]))
            acid_n = {a: st.number_input(f"mol {a} per mol", 0.0, 10.0, 1.0, key=f"an_{a}") for a in acids}
            ions = st.multiselect("Ions released", list(store.data["ions"]))
            ion_n = {i: st.number_input(f"mol {i} per mol", 0.0, 10.0, 1.0, key=f"in_{i}") for i in ions}
            src = st.text_input("Source", key="csrc")
            hz = st.text_input("Hazard note (optional): shown when the chemical is chosen", key="chz")
            if st.form_submit_button("Add compound"):
                try:
                    store.add_compound(n, f, k, acid_n, ion_n, src, assay, hazard=hz); store.data["compounds"][n.strip()]["user"] = True; store.save(); st.success("Added.")
                except (CompoundError, ValueError) as e:
                    st.error(str(e))


    st.divider()
    st.caption(COPYRIGHT)
    st.session_state.temp_x, st.session_state.anim_on = temp_x, bool(anim)
    return delay


if main():                                  # the animation is playing: hold the old table, then show the new one
    time.sleep(ANIM_SECONDS)
    st.rerun()
elif st.session_state.get("temp_show"):
    if st.session_state.anim_on and not st.session_state.get("temp_now"):
        time.sleep(ANIM_SHORT)                 # let the thermometer finish moving
    st.session_state.temp_show = st.session_state.temp_now = False
    if st.session_state.temp_x:
        st.session_state.temp_mute = not st.session_state.get("temp_msgs", True)
        temp_dialog(st.session_state.temp_x)
