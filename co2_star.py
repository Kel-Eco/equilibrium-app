"""Split of uncharged dissolved CO2, written CO2*, into CO2(aq) and true carbonic acid.

The solver carries CO2* under the id "H2CO3", because the usual pKa1 (6.35) and the CO2 solubility are both defined for the sum.
Ratio KD = [CO2(aq)] / [H2CO3]: Soli and Byrne (2002), in 0.65 molal NaCl: about 840 at 15 C, 848 at 25 C and 878 at 32.5 C.
"""
KD_POINTS = ((15.0, 840.0), (25.0, 848.0), (32.5, 878.0))
M_CO2, M_H2CO3 = 44.009, 62.024


def KD(T_C):
    """Curve through the three published values; held at the end values outside 15-32.5 C."""
    T = min(max(T_C, 15.0), 32.5)
    out = 0.0
    for i, (ti, ki) in enumerate(KD_POINTS):
        w = 1.0
        for j, (tj, _) in enumerate(KD_POINTS):
            if j != i:
                w *= (T - tj) / (ti - tj)
        out += w * ki
    return out


def parts(res):
    """None without dissolved CO2, otherwise the ratio and one row for each component."""
    row = next((x for x in res["species"] if x["species"] == "H2CO3"), None)
    if not row:
        return None
    k = KD(res["T"])
    share = {"CO2(aq)": k / (1 + k), "H2CO3 (true carbonic acid)": 1 / (1 + k)}
    mass = {"CO2(aq)": M_CO2, "H2CO3 (true carbonic acid)": M_H2CO3}
    return {"KD": k, "outside": not 15 <= res["T"] <= 32.5, "total": row["mol/kg water"],
            "rows": [{"component": n, "share of CO2*": f, "mol/L": f * row["mol/L"], "mol/kg water": f * row["mol/kg water"],
                      "mass conc. (mg/L)": f * row["mol/L"] * mass[n] * 1000} for n, f in share.items()]}
