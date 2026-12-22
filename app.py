"""Streamlit front end. Run:  streamlit run app.py"""
import pandas as pd
import streamlit as st

from locker import Locker
from compounds import CompoundStore, CompoundError
from solver import Beaker, CAPACITY_mL, FILL_LIMIT_mL
import equations
from ui_svg import beaker_svg
from datetime import datetime
import time
from ui_svg import D as ANIM_SECONDS
from references import REFERENCES
import pss78
import datadir
import sys
import safety
from solutions import SolutionStore, SolutionError

st.set_page_config(page_title="Equilibrium beaker", layout="wide")

BADGE = {"good": "#2e7d32", "estimated": "#b26a00", "low": "#c62828", "unreliable": "#7b1fa2", "out of range": "#7b1fa2"}


def get_beaker():
    if "beaker" not in st.session_state:
        loc = Locker(datadir.path("locker.json"))
        st.session_state.locker = loc
        st.session_state.store = CompoundStore(loc)
        import extra_chemicals
        extra_chemicals.install(loc, st.session_state.store)
        st.session_state.beaker = Beaker(loc, st.session_state.store)
        # the beaker starts empty: the user fills it first (no dry chemicals before there is water)
        st.session_state.solstore = SolutionStore()
        st.session_state.popped = set()
        st.session_state.flash = None
    return st.session_state.beaker


@st.dialog("\u26a0 Safety warning")
def safety_dialog(items, disclaimer):
    for i in items:
        st.markdown(f"**{i['title']}**  \n{i['text']}")
    st.caption(disclaimer)
    if st.button("I understand", type="primary"):
        st.rerun()


# which equation explains which table column / metric
COLUMN_NODE = {"charge": "charge_balance", "mol/L": "conc", "density (g/mL)": "conc", "activity coeff.": "gamma"}
METRIC_NODE = {"pH": "pH", "kappa": "conductivity", "T": "temperature", "I": "ionic_strength", "V": "density", "rho": "density"}


def node_for_cell(species, column, N):
    if column == "species":
        return {"H+": "pH", "OH-": "kw"}.get(species) or ("mass_action" if "mass_action" in N else "charge_balance")
    if column == "mol/kg water":
        return "mass_action" if "mass_action" in N else "charge_balance"
    return COLUMN_NODE.get(column)


def run_add(b, fn):
    """Run an addition: keep the old table on screen until the animation ends, then refresh."""
    try:
        try:
            st.session_state.prev_result = b.result() if b.water_g > 0 else None
        except Exception:
            st.session_state.prev_result = None
        st.session_state.prev_log = list(b.log)
        fn()
        st.rerun()
    except ValueError as e:
        st.error(str(e))


def main():
    b = get_beaker()
    store, locker = st.session_state.store, st.session_state.locker
    solstore = st.session_state.solstore
    st.title("Equilibrium beaker")
    st.caption("Research and teaching sketch. Check the confidence label and warnings on every result.")

    # ---------------------------------------------------------------- sidebar: fill
    with st.sidebar:
        st.header("1. Fill the beaker")
        T = st.number_input("Starting temperature (°C)", 0.0, 50.0, float(b.T0), 0.5, disabled=b.has_additions,
                            help="Everything you add starts at this temperature. It is locked once additions begin; use Reset to change it.")
        kind = st.radio("Starting solution", ["Deionized water", "Seawater-proportion solution"])
        vol = st.number_input("Volume (mL)", 10.0, FILL_LIMIT_mL, 1000.0, 10.0)
        S = 0.0
        if kind != "Deionized water":
            mode = st.radio("Set by", ["Salinity", "Conductivity"], horizontal=True)
            if mode == "Salinity":
                S = st.slider("Practical salinity", 0.0, 40.0, 35.0, 0.1)
            else:
                c = st.slider("Conductivity at the temperature above (mS/cm)", 0.0,
                              float(round(pss78.conductivity(40.0, T), 2)), float(round(pss78.conductivity(35.0, T), 2)), 0.05)
                S = pss78.salinity(c, T) if c > 0 else 0.0
                S = min(max(S, 0.0), 40.0)
            st.write(f"Salinity {S:.2f}  →  {pss78.conductivity(S, T):.3f} mS/cm (PSS-78)")
        if st.button("Fill beaker", type="primary", width='stretch'):
            try:
                b.fill("DI" if kind == "Deionized water" else "seawater", vol, S, T_C=T)
                st.session_state.popped = set()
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
        pick = st.selectbox("Chemical", names, format_func=lambda n: f"{store.get(n)['formula']}  —  {n}") if names else None
        c = store.get(pick) if pick else None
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
        show_anim = st.checkbox("Show animation", value=True)
        c1, c2 = st.columns(2)
        empty = b.water_g <= 0
        if empty:
            st.caption("The beaker is empty. Fill it (step 1) before adding chemicals.")
        if c1.button("Add & mix", type="primary", disabled=pick is None or empty, width="stretch"):
            if by == "Mass (g)":
                run_add(b, lambda: b.add(pick, amt))
            else:
                run_add(b, lambda: b.add_volume(pick, amt, molarity))
        if c2.button("Undo last", width="stretch", disabled=not b._history):
            b.undo()
            st.rerun()
        st.divider()
        if st.button("Reset: empty the beaker", width="stretch"):
            b.reset()
            b.T0 = b.T = float(T)          # the starting temperature is unlocked again
            st.session_state.popped = set()
            st.session_state.prev_result = None
            st.session_state.eq_focus = None
            st.rerun()
        if pick:
            M = store.masses(pick)[0]
            dens = f"; density {c['density']:g} g/mL" if c.get("density") else ""
            st.caption(f"{by_kind.get(c['kind'], c['kind'])}; M = {M:.3f} g/mol; assay {c['assay']*100:g}%{dens}. {c['note']}")
        st.divider()
        st.header("3. Solution locker")
        with st.expander("Save or reuse a named solution"):
            st.caption("Saves the beaker's recipe and composition to solutions.json (on a computer: next to the app; in the browser version: this browser's storage).")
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
                st.caption(f"{sol.get('notes') or 'No notes.'}  \nWhen saved: pH {snap['pH']:.2f}, I = {snap['I']:.3g} mol/kg, "
                           f"{snap['kappa_mScm']:.3g} mS/cm, {snap['T']:.1f} \u00b0C, {snap['volume_mL']:.0f} mL "
                           f"({snap['model']}, {snap['confidence']}). Recipe: {len(sol['recipe'])} additions.")
                sv = st.number_input("Volume to add as a reagent (mL)", 0.0, 1500.0, 10.0, 1.0, key="sol_vol")
                r1, r2 = st.columns(2)
                if r1.button("Add as reagent", width="stretch", disabled=b.water_g <= 0, key="sol_add"):
                    run_add(b, lambda: b.add_solution(sol, sv))
                if r2.button("Load recipe", width="stretch", key="sol_load",
                             help="Replaces the beaker contents with this solution's recipe, step by step."):
                    try:
                        b.replay(sol, solstore)
                        st.session_state.popped = set()
                        st.rerun()
                    except (SolutionError, ValueError, KeyError) as e:
                        st.error(f"Could not rebuild this recipe: {e}")
                if st.button("Delete saved solution", width="stretch", key="sol_del"):
                    solstore.delete(spick)
                    st.rerun()
                st.caption("As a reagent, only the totals are used: the speciation is re-solved in the new beaker. The reagent is "
                           "taken to be at the starting temperature and no heat of mixing is included.")

    # ---------------------------------------------------------------- main
    left, right = st.columns([1, 2])
    with left:
        la = b.last_add
        anim = la if (show_anim and la and la["id"] != st.session_state.get("anim_done")) else None
        delay = bool(anim and st.session_state.get("prev_result"))
        if la:
            st.session_state.anim_done = la["id"]          # play each addition's animation once
        svg = beaker_svg(b.volume_mL(), (b.fill_info or {}).get("S", 0.0), b.T, b.T0, CAPACITY_mL, anim, stirring=b.water_g > 0)
        st.markdown("\n".join(l for l in svg.splitlines() if l.strip()), unsafe_allow_html=True)   # a blank line would end the HTML block
        if b.volume_mL() > CAPACITY_mL:
            st.error("The beaker would overflow.")
    with right:
        r = None
        if b.water_g <= 0:
            st.info("The beaker is empty. Use step 1 in the sidebar to fill it with deionized water or a seawater-proportion solution; the results appear here once there is a solution.")
        else:
            try:
                r = st.session_state.prev_result if delay else b.result()
            except Exception as e:
                st.error(f"Could not solve this composition: {e}")
                r = None
            if r and delay:
                st.info("Adding and mixing\u2026 the table updates when the addition is finished.")
            if r:
                color = BADGE.get(r["confidence"], "#555")
                st.markdown(f"<span style='background:{color};color:white;padding:3px 10px;border-radius:10px'>"
                            f"{r['model']} model · confidence: {r['confidence']}</span> &nbsp; {r['conf_note']}",
                            unsafe_allow_html=True)
                N, roots = equations.build_tree(r)
                if not delay:
                    sa = safety.assess(r, b, store)
                    if sa["items"]:
                        st.markdown("**Safety notes**")
                        for lvl, box in (("danger", st.error), ("caution", st.warning), ("info", st.info)):
                            its = [i for i in sa["items"] if i["level"] == lvl]
                            if its:
                                box("\n\n".join(f"**{i['title']}.** {i['text']}" for i in its))
                        st.caption(sa["disclaimer"])
                    dk = safety.danger_keys(sa)
                    new_danger = [i for i in sa["items"] if i["level"] == "danger" and i["key"] not in st.session_state.popped]
                    st.session_state.popped = dk
                    if new_danger and b.adds:
                        safety_dialog([i for i in sa["items"] if i["level"] == "danger"], sa["disclaimer"])
                m1, m2, m3 = st.columns(3)
                m4, m5, m6 = st.columns(3)
                m1.metric("pH (\u2212log a\u2095)", f"{r['pH']:.2f}")
                if r["kappa_mScm"] >= 0.01:
                    m2.metric("Conductivity (mS/cm)", f"{r['kappa_mScm']:.3f}")
                else:
                    m2.metric("Conductivity (\u00b5S/cm)", f"{r['kappa_mScm']*1000:.2f}")
                m3.metric("Temperature (\u00b0C)", f"{r['T']:.2f}", delta=(f"{r['dT_total']:+.2f} K" if r["adds"] else None), delta_color="off")
                m4.metric("Ionic strength (mol/kg)", f"{r['I']:.4g}")
                m5.metric("Volume (mL)", f"{r['volume_mL']:.0f}")
                m6.metric("Density (g/mL)", f"{r['density_g_mL']:.4f}")
                for col, key in ((m1, "pH"), (m2, "kappa"), (m3, "T"), (m4, "I"), (m5, "V"), (m6, "rho")):
                    if col.button("\u0192 equation", key=f"eqb_{key}", help="Show the equation behind this value"):
                        st.session_state.eq_focus = METRIC_NODE[key]
                if r.get("pH_total") is not None:
                    st.caption(f"pH on the total scale (includes HSO\u2084\u207b): {r['pH_total']:.2f}")
                st.caption("Density is approximate. The species table's density is each species' mass per mL of solution "
                           "(molarity \u00d7 molar mass / 1000). Temperature is an approximate adiabatic estimate.")
                if "davies_compare" in r:
                    st.caption(f"For comparison, Davies alone gives pH {r['davies_compare']['pH']:.2f}.")
                focus_slot = st.container()
                df = pd.DataFrame(r["species"])
                st.subheader("Species")
                st.caption("Click a value in the table to see the equation that produces it.")
                ev = st.dataframe(df.style.format({"mol/L": "{:.4g}", "mol/kg water": "{:.4g}", "density (g/mL)": "{:.4g}", "activity coeff.": "{:.3f}"}),
                                  hide_index=True, width='stretch', on_select="rerun", selection_mode="single-cell", key="species_tbl")
                try:
                    cells = list(ev.selection.cells) if ev is not None else []
                except Exception:
                    cells = []
                cell = tuple(cells[0]) if cells else None
                if cell != st.session_state.get("last_cell"):
                    st.session_state.last_cell = cell
                    if cell is not None and cell[0] < len(df):
                        node = node_for_cell(df.iloc[cell[0]]["species"], cell[1], N)
                        if node:
                            st.session_state.eq_focus = node
                focus = st.session_state.get("eq_focus")
                if focus and focus in N:
                    with focus_slot:
                        with st.container(border=True):
                            h1, h2 = st.columns([5, 1])
                            h1.markdown(f"**Equation for the value you clicked: {N[focus]['name']}**")
                            if h2.button("Close", key="eq_close"):
                                st.session_state.eq_focus = None
                                st.rerun()
                            st.markdown(equations.to_html(N, [focus], True), unsafe_allow_html=True)
                for w in r["warnings"]:
                    st.warning(w)
                st.subheader("Equations used")
                st.caption("Simplest first. Indented equations feed the one above them. Hover over \u24d8 for what each one is for, with Wikipedia links. "
                           "Click a title to open or close it.")
                open_all = st.checkbox("Expand all equations", value=False)
                st.markdown(equations.to_html(N, roots, open_all), unsafe_allow_html=True)
                with st.expander("References used for this result"):
                    for k in r["refs"]:
                        ref = REFERENCES[k]
                        doi = f" https://doi.org/{ref['doi']}" if ref["doi"] else ""
                        st.markdown(f"**[{k}]** {ref['cite']}{doi}  \n*Used for:* {ref['used_for']}")
        if b.water_g > 0 and r:
            stamp = datetime.now().strftime("%Y%m%d_%H%M")
            if sys.platform == "emscripten":
                # the browser version cannot start file downloads: show the text with a copy button instead
                with st.expander("Copy results (text) and species table (CSV)"):
                    st.caption("Use the copy icon at the top right of each box.")
                    st.code(equations.report_text(r, b, REFERENCES), language=None)
                    st.code(pd.DataFrame(r["species"]).to_csv(index=False), language=None)
            else:
                d1, d2 = st.columns(2)
                d1.download_button("Download results (.txt)", equations.report_text(r, b, REFERENCES),
                                   file_name=f"equilibrium_results_{stamp}.txt", mime="text/plain", width="stretch")
                d2.download_button("Download species table (.csv)", pd.DataFrame(r["species"]).to_csv(index=False),
                                   file_name=f"equilibrium_species_{stamp}.csv", mime="text/csv", width="stretch")
        with st.expander("What has been added"):
            for line in (st.session_state.get("prev_log", b.log) if delay else b.log):
                st.write("• " + line)

    # ---------------------------------------------------------------- lower panels
    with st.expander("All references and their status"):
        for k, ref in REFERENCES.items():
            doi = f" https://doi.org/{ref['doi']}" if ref["doi"] else ""
            st.markdown(f"**[{k}]** ({ref['status']}) {ref['cite']}{doi}  \n*Used for:* {ref['used_for']}")
    with st.expander("Chemical locker: add a chemical or ion"):
        st.caption("A source is required. New entries are saved as unverified.")
        with st.form("addion"):
            st.markdown("**New ion**")
            a, c_, d = st.columns(3)
            iid, ichg, ilam = a.text_input("Ion id (e.g. Li+)"), c_.number_input("Charge", -4, 4, 1), d.number_input("λ0 (S cm²/mol)", 0.0, 500.0, 0.0)
            isrc = st.text_input("Source", key="isrc")
            if st.form_submit_button("Add ion"):
                try:
                    store.add_ion(iid, ichg, ilam, isrc); st.success("Added.")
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
            hz = st.text_input("Hazard note shown in the safety warnings (optional)", key="chz")
            if st.form_submit_button("Add compound"):
                try:
                    store.add_compound(n, f, k, acid_n, ion_n, src, assay, hazard=hz); st.success("Added.")
                except (CompoundError, ValueError) as e:
                    st.error(str(e))


    return delay


if main():                                  # the animation is playing: hold the old table, then show the new one
    time.sleep(ANIM_SECONDS)
    st.rerun()
