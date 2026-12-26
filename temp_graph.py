"""Graph of any result against temperature for the solution in the beaker, sealed and open to the air."""
import altair as alt
import pandas as pd
import streamlit as st

import equations
import ph_scales

TEMPS = tuple(range(0, 51, 5))


def _key(b, r):
    return (tuple(sorted(b.acids.items())), tuple(sorted(b.ions.items())), b.water_g, b.dissolved_g, b.air_ppm, b.model_choice)


def show(b, r, scale):
    if not st.toggle("Graph against temperature", key="temp_graph", help="Uses the present contents of the beaker, from 0 to 50 \u00b0C."):
        return
    quant = {ph_scales.LABEL[scale]: lambda x: x["ph_scales"][scale], "Conductivity (mS/cm)": lambda x: x["kappa_mScm"],
             "Density (g/mL)": lambda x: x["density_g_mL"], "Volume (mL)": lambda x: x["volume_mL"], "Ionic strength (mol/kg)": lambda x: x["I"]}
    if r.get("saturation"):
        for k in r["saturation"]["omega"]:
            quant[f"Saturation \u03a9, {k}"] = lambda x, k=k: x["saturation"]["omega"][k] if x.get("saturation") else 0.0
    conc = lambda i: lambda x: next((s["mol/kg water"] for s in x["species"] if s["species"] == i), 0.0)
    for s in r["species"]:
        quant[f"{equations.show_id(s['species'])} (mol/kg water)"] = conc(s["species"])
    pick = st.selectbox("Show", list(quant), key="temp_quant")
    f = quant.get(pick) or next(iter(quant.values()))
    key = _key(b, r)
    if (st.session_state.get("temp_curve") or (None,))[0] != key:
        with st.spinner("Calculating from 0 to 50 \u00b0C\u2026"):
            st.session_state.temp_curve = (key, b.curve(TEMPS, False), b.curve(TEMPS, True))
    _, sealed, opened = st.session_state.temp_curve
    df = pd.DataFrame([{"Temperature (\u00b0C)": T, pick: f(x), "Beaker": n} for n, c in (("Sealed", sealed), ("Open to air", opened)) for T, x in c])
    now = pd.DataFrame([{"Temperature (\u00b0C)": r["T"], pick: f(r), "Beaker": "Open to air" if r["open_air"] else "Sealed"}])
    # ":" and brackets have a meaning in Altair field names, so plain names are used and the titles set separately
    df.columns, now.columns = ["T", "y", "b"], ["T", "y", "b"]
    col = alt.Color("b:N", title=None, scale=alt.Scale(domain=["Sealed", "Open to air"], range=["#c2410c", "#2563eb"]), legend=alt.Legend(orient="top"))
    x = alt.X("T:Q", title="Temperature (\u00b0C)", scale=alt.Scale(domain=[0, max(50, float(r["T"]))]))
    lo, hi = min(df.y.min(), now.y.min()), max(df.y.max(), now.y.max())
    pad = max((hi - lo) * 0.08, abs(hi) * 1e-3, 1e-12)
    y = alt.Y("y:Q", title=pick, scale=alt.Scale(domain=[lo - pad, hi + pad], nice=False))
    tip = [alt.Tooltip("b:N", title="Beaker"), alt.Tooltip("T:Q", title="\u00b0C", format=".1f"), alt.Tooltip("y:Q", title=pick, format=".5~g")]
    lines = alt.Chart(df).mark_line(strokeWidth=2, point=alt.OverlayMarkDef(size=28)).encode(x=x, y=y, color=col, strokeDash=alt.StrokeDash("b:N", legend=None, scale=alt.Scale(domain=["Sealed", "Open to air"], range=[[1, 0], [6, 4]])), tooltip=tip)
    dot = alt.Chart(now).mark_point(size=170, strokeWidth=2.5, filled=False, color="#111").encode(x=x, y=y, tooltip=tip)
    st.altair_chart((lines + dot).properties(height=280), width="stretch")
    msg = "The black ring is the beaker now. Sealed keeps the present total carbon. Open to air matches CO\u2082 to the air at each temperature."
    if len(opened) < len(TEMPS) or len(sealed) < len(TEMPS):
        msg += " Temperatures the app could not solve are left out."
    st.caption(msg)
