"""Bibliography for the equilibrium app. The GUI's References panel reads this file, and the locker
records point to these keys through their 'source' field.

status:
  implemented  - equations or parameters from this work are in the code now
  validated    - values from this work were compared against a calculation or data in this project
  consulted    - read for method or context; nothing from it is coded yet
  planned      - will be used by a feature that is not built yet
Only DOIs that appeared in the sources read for this project are filled in; others are left blank
rather than guessed.

CHECK BEFORE PUBLISHING: the titles, journal volumes and page numbers for Pitzer1991, PitzerMayorga1973,
Dickson1990, Archer1992, Plummer1988, PSS78 and CleggWhitfield1995 (title) were written from memory, not
copied from the papers. Journal, year and authors of most of these were confirmed from the reference lists
of Humphreys et al. 2022 and the SI; the page numbers and full titles were not.
"""

REFERENCES = {
    "Pitzer1991": dict(
        cite="Pitzer, K.S. (1991) Ion interaction approach: theory and data correlation. In: Activity "
             "Coefficients in Electrolyte Solutions, 2nd ed., CRC Press.",
        doi="", status="implemented",
        used_for="General Pitzer equations: Debye-Hueckel term, B, C, theta, psi, osmotic and activity coefficients."),
    "Pitzer1975": dict(
        cite="Pitzer, K.S. (1975) Thermodynamics of electrolytes. V. Effects of higher-order electrostatic "
             "terms. J. Solution Chem. 4, 249-265.",
        doi="10.1007/BF00646562", status="implemented",
        used_for="Unsymmetrical mixing terms (E-theta) for ions of the same sign and different charge."),
    "PitzerMayorga1973": dict(
        cite="Pitzer, K.S. and Mayorga, G. (1973) Thermodynamics of electrolytes. II. Activity and osmotic "
             "coefficients for strong electrolytes with one or both ions univalent. J. Phys. Chem. 77, 2300-2308.",
        doi="", status="implemented",
        used_for="Binary parameters for simple 1:1, 2:1 and 1:2 electrolytes ."),
    "PitzerRoySilvester1977": dict(
        cite="Pitzer, K.S., Roy, R.N. and Silvester, L.F. (1977) Thermodynamics of electrolytes. 7. Sulfuric "
             "acid. J. Am. Chem. Soc. 99(15), 4930-4936.",
        doi="", status="consulted",
        used_for="Original Pitzer treatment of H2SO4 with K(HSO4-) = 0.0105; two equally good parameter sets exist."),
    "WatersMillero2013": dict(
        cite="Waters, J.F. and Millero, F.J. (2013) The free proton concentration scale for seawater pH. "
             "Mar. Chem. 149, 8-22.",
        doi="", status="implemented",
        used_for="Artificial-seawater Pitzer model (25 C parameter set in pitzer_wm.py), as amended by Humphreys et al. 2022."),
    "CleggWhitfield1995": dict(
        cite="Clegg, S.L. and Whitfield, M. (1995) A chemical model of seawater including dissolved ammonia "
             "and the stoichiometric dissociation constant of ammonia in estuarine water and seawater from "
             "-2 to 40 C. Geochim. Cosmochim. Acta 59, 2403-2421.",
        doi="", status="validated",
        used_for="Second, independent artificial-seawater parameter set; its Table S26 is used as a check."),
    "Humphreys2022": dict(
        cite="Humphreys, M.P., Waters, J.F., Turner, D.R., Dickson, A.G. and Clegg, S.L. (2022) Chemical "
             "speciation models based upon the Pitzer activity coefficient equations, including the "
             "propagation of uncertainties: Artificial seawater from 0 to 45 C. Mar. Chem. 244, 104095.",
        doi="10.1016/j.marchem.2022.104095", status="implemented",
        used_for="Parameter tables S6-S20 (25 C), verification Table S21, K(HSO4-) discussion, pH-scale definitions, uncertainty approach."),
    "Clegg2022": dict(
        cite="Clegg, S.L., Waters, J.F., Turner, D.R. and Dickson, A.G. (2022) Chemical speciation models "
             "based upon the Pitzer activity coefficient equations, including the propagation of "
             "uncertainties. II. Tris buffers in artificial seawater at 25 C, and an assessment of the "
             "seawater 'Total' pH scale. Mar. Chem. 244, 104096.",
        doi="10.1016/j.marchem.2022.104096", status="consulted",
        used_for="Tris buffer extension and the total pH scale (not yet used)."),
    "Clegg2023": dict(
        cite="Clegg, S.L., Waters, J.F., Turner, D.R. and Dickson, A.G. (2023) Chemical speciation models "
             "based upon the Pitzer activity coefficient equations, including the propagation of "
             "uncertainties. III. Seawater from the freezing point to 45 C, including acid-base equilibria. "
             "Mar. Chem. 250, 104196.",
        doi="10.1016/j.marchem.2022.104196", status="planned",
        used_for="Full seawater model with borate, carbonate, fluoride and ion pairs; stated limitation: borate/carbonate "
                 "constants are not yet reproduced to experimental accuracy."),
    "Dickson1990": dict(
        cite="Dickson, A.G., Wesolowski, D.J., Palmer, D.A. and Mesmer, R.E. (1990) Dissociation constant of "
             "bisulfate ion in aqueous sodium chloride solutions to 250 C. J. Phys. Chem. 94, 7978-7985.",
        doi="", status="consulted",
        used_for="K(HSO4-) = 0.01086 at 25 C, recommended by Humphreys et al. 2022 (cited there; this paper itself not read)."),
    "Archer1992": dict(
        cite="Archer, D.G. (1992) Thermodynamic properties of the NaCl + H2O system II. Thermodynamic "
             "properties of NaCl(aq), NaCl.2H2O(cr), and phase equilibria. J. Phys. Chem. Ref. Data 21, 793-829.",
        doi="", status="consulted",
        used_for="Reference NaCl evaluation; source of the C(1)/omega parameter form."),
    "Plummer1988": dict(
        cite="Plummer, L.N., Parkhurst, D.L., Fleming, G.W. and Dunkle, S.A. (1988) A computer program "
             "incorporating Pitzer's equations for calculation of geochemical reactions in brines. "
             "USGS Water-Resources Investigations Report 88-4153.",
        doi="", status="consulted",
        used_for="PHRQPITZ / PHREEQC pitzer.dat conventions; candidate cross-check for the engine."),
    "PSS78": dict(
        cite="UNESCO (1981) Background papers and supporting data on the Practical Salinity Scale 1978. "
             "UNESCO Technical Papers in Marine Science 37.",
        doi="", status="implemented",
        used_for="Conductivity-salinity relation for the 0-40 salinity input bar (seawater-proportion mixtures)."),
    "Hill1986": dict(
        cite="Hill, K.D., Dauphinee, T.M. and Woods, D.J. (1986) The extension of the Practical Salinity Scale "
             "1978 to low salinities. IEEE J. Oceanic Eng. 11(1), 109-112. (Citation written from memory; verify.)",
        doi="", status="implemented",
        used_for="Salinity-conductivity relation below S = 2 (pss78.py)."),
    "MoSpeciation": dict(
        cite="Crea, F., De Stefano, C., Irto, A., Milea, D., Pettignano, A. and Sammartano, S. (2017) Modeling the acid-base properties of "
             "molybdate(VI) in different ionic media, ionic strengths and temperatures, by EDH, SIT and Pitzer equations. J. Mol. Liq. 229, "
             "15-26. Values read from the compilation at equilibriumdata.github.io/docs/COST/Mo.pdf (the paper itself was not read).",
        doi="", status="implemented",
        used_for="Molybdate protonation and heptamolybdate formation constants (log beta at 25 C, I = 0), used as one consistent set."),
    "Goldberg2002": dict(
        cite="Goldberg, R.N., Kishore, N. and Lennen, R.M. (2002) Thermodynamic quantities for the ionization reactions of buffers. "
             "J. Phys. Chem. Ref. Data 31, 231-370. Values read from the authors' CRC summary table.",
        doi="10.1063/1.1416902", status="implemented",
        used_for="pKa and heat of ionization of acetic, boric, carbonic, citric, oxalic, phosphoric, phthalic, sulfuric (2nd step) and tartaric "
                 "acids, ammonium and tris."),
    "CRC84pKa": dict(
        cite="CRC Handbook of Chemistry and Physics, 84th ed. (2004), acid dissociation constants, as reproduced in the open textbook "
             "Introductory Chemistry (opentextbc.ca), Appendix B.",
        doi="", status="implemented", used_for="pKa of hydrofluoric and formic acids."),
    "VanysekPhreeqc": dict(
        cite="Vanysek, P., Ionic conductivity and diffusion at infinite dilution, CRC Handbook of Chemistry and Physics; and USGS PHREEQC v3 "
             "diffusion coefficients. Both read from the table at aqion.de/en/site/diffusion-coefficients.",
        doi="", status="implemented", used_for="Check on limiting ion conductivities; the values used agree within 4 %, except where replaced "
             "by the table value. H2PO4- and HPO4(2-) follow Vanysek; PHREEQC is about 10 % lower."),
    "CODATA1989": dict(
        cite="Cox, J.D., Wagman, D.D. and Medvedev, V.A. (1989) CODATA Key Values for Thermodynamics. Hemisphere, New York. Used with the "
             "NIST value for liquid H2SO4 (-814.0 kJ/mol).",
        doi="", status="implemented", used_for="Heat of dissolving sulfuric acid to H+ and HSO4-, and the heat of forming water from H+ and OH-."),
    "Parker1965": dict(
        cite="Parker, V.B. (1965) Thermal properties of aqueous uni-univalent electrolytes. NSRDS-NBS 2. Values read from reproductions of the "
             "CRC Handbook table that is based on it.",
        doi="10.6028/NBS.NSRDS.2", status="implemented", used_for="Heats of solution at infinite dilution for simple 1:1 salts, bases and acids."),
    "HMW1984": dict(
        cite="Harvie, C.E., Moller, N. and Weare, J.H. (1984) The prediction of mineral solubilities in natural waters. Geochim. Cosmochim. "
             "Acta 48, 723-751. Values read from Pytzer 0.6.0.",
        doi="", status="implemented", used_for="Pitzer values for Na-Cl, Na-HSO4 and Na-OH, and the mixing terms theta and psi."),
    "PitzerKim1974": dict(
        cite="Pitzer, K.S. and Kim, J.J. (1974) Thermodynamics of electrolytes. IV. Activity and osmotic coefficients for mixed electrolytes. J. Am. Chem. Soc. 96, 5701-5707. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer mixing terms for simple salt mixtures."),
    "PitzerSilvester1976": dict(
        cite="Pitzer, K.S. and Silvester, L.F. (1976) Thermodynamics of electrolytes. VI. Weak electrolytes including H3PO4. J. Solution Chem. 5, 269-278. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer terms for undissociated phosphoric acid."),
    "Hershey1989": dict(
        cite="Hershey, J.P., Fernandez, M. and Millero, F.J. (1989) The dissociation of phosphoric acid in NaCl and NaMgCl solutions at 25 C. J. Solution Chem. 18, 875-891. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer mixing terms of chloride with phosphate ions."),
    "Simonson1987": dict(
        cite="Simonson, J.M., Roy, R.N., Roy, L.N. and Johnson, D.A. (1987) The thermodynamics of aqueous borate solutions I. J. Solution Chem. 16, 791-803. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer values for sodium and potassium borate."),
    "Simonson1988": dict(
        cite="Simonson, J.M., Roy, R.N., Mrad, D., Lord, P., Roy, L.N. and Johnson, D.A. (1988) The thermodynamics of aqueous borate solutions II. J. Solution Chem. 17, 435-446. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer values for calcium and magnesium borate."),
    "FelmyWeare1986": dict(
        cite="Felmy, A.R. and Weare, J.H. (1986) The prediction of borate mineral equilibria in natural waters. Geochim. Cosmochim. Acta 50, 2771-2783. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer terms for boric acid and borate mixtures."),
    "CleggBrimblecombe1989": dict(
        cite="Clegg, S.L. and Brimblecombe, P. (1989) Solubility of ammonia in pure aqueous and multicomponent solutions. J. Phys. Chem. 93, 7237-7248. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="", status="implemented", used_for="Pitzer terms for dissolved ammonia."),
    "MilleroPierrot1998": dict(
        cite="Millero, F.J. and Pierrot, D. (1998) A chemical equilibrium model for natural waters. Aquat. Geochem. 4, 153-199. Values read from the Pytzer 0.6.0 source code; the paper itself was not read.",
        doi="10.1023/A:1009656023546", status="implemented", used_for="Pitzer values for ammonium fluoride and some mixing terms."),
    "PlummerBusenberg1982": dict(
        cite="Plummer, L.N. and Busenberg, E. (1982) The solubilities of calcite, aragonite and vaterite in CO2-H2O solutions between 0 and "
             "90 C, and an evaluation of the aqueous model for the system CaCO3-CO2-H2O. Geochim. Cosmochim. Acta 46, 1011-1040.",
        doi="10.1016/0016-7037(82)90056-4", status="implemented", used_for="Formation constant of the CaCO3 ion pair."),
    "NEA2020": dict(
        cite="OECD Nuclear Energy Agency (2020) Second update on the chemical thermodynamics of U, Np, Pu, Am and Tc, NEA No. 7500, "
             "Appendix B: ionic strength corrections, Tables B-6 and B-7 (specific ion interaction coefficients).",
        doi="", status="implemented", used_for="The SIT equation and its ion-interaction coefficients (epsilon)."),
    "Xiong2006": dict(
        cite="Xiong, Y. (2006) Estimation of medium effects on equilibrium constants in moderate and high ionic strength solutions at elevated "
             "temperatures by using specific interaction theory (SIT). Geochem. Trans. 7, 4. (Title from memory.)",
        doi="10.1186/1467-4866-7-4", status="implemented", used_for="SIT coefficient for calcium with acetate."),
    "Pytzer": dict(
        cite="Humphreys, M.P. et al., Pytzer 0.6.0, open-source Pitzer model software (pytzer.readthedocs.io). Its transcription of the "
             "published constants was used as the source of the numbers; none of its code is used here.",
        doi="", status="implemented", used_for="Transcribed Pitzer constants."),
    "Davies1962": dict(
        cite="Davies, C.W. (1962) Ion Association. Butterworths, London. (Davies equation; citation from memory.)",
        doi="", status="implemented",
        used_for="Activity coefficients in dilute solutions: log g = -A z^2 [sqrt(I)/(1+sqrt(I)) - 0.3 I]."),
    "CRCHandbook": dict(
        cite="CRC Handbook of Chemistry and Physics (any recent edition). Dissociation constants, enthalpies and "
             "limiting ionic conductivities. General source for the starter values that are still marked 'not yet checked'.",
        doi="", status="implemented",
        used_for="pKa, enthalpy and limiting molar ionic conductivity (lambda0) starter values."),
    "UNESCO1983": dict(
        cite="Fofonoff, N.P. and Millard, R.C. (1983) Algorithms for computation of fundamental properties of "
             "seawater. UNESCO Technical Papers in Marine Science 44. (Pure-water density polynomial; citation from memory.)",
        doi="", status="implemented",
        used_for="Density of pure water as a function of temperature; seawater/solution density is only an approximation."),
    "WaterKw": dict(
        cite="Source of the pKw(T) fit used in pitzer.py (4470.99/T - 6.0875 + 0.01706 T) has NOT been confirmed.",
        doi="", status="implemented",
        used_for="Water autoionization constant versus temperature. Check before research use."),
    "ThermalModel": dict(
        cite="Temperature estimate: heats of solution (as supplied, into water), H+ + OH- neutralisation at -55.8 kJ/mol "
             "and a linear solution heat-capacity fit are this app's own approximations. Values were entered from memory "
             "(CRC-type tables) except where Parker 1965 is cited.",
        doi="", status="implemented",
        used_for="Adiabatic temperature change after each addition; accurate only to a best guess."),
    "ConductivityModel": dict(
        cite="Conductivity here is kappa = sum(lambda0_i c_i) r(I) with an empirical r(I) fitted to NaCl. This is "
             "this app's own approximation, not a published model.",
        doi="", status="implemented",
        used_for="Solution conductivity; typical error several percent at low I, larger at high I or for acids."),
    "Millero2008": dict(
        cite="Millero, F.J., Feistel, R., Wright, D.G. and McDougall, T.J. (2008) The composition of Standard Seawater and the definition of the "
             "Reference-Composition Salinity Scale. Deep-Sea Res. I 55(1), 50-72. Values read from Pytzer 0.6.0.",
        doi="10.1016/j.dsr.2007.10.001", status="implemented", used_for="Composition of natural seawater."),
    "Weiss1974": dict(
        cite="Weiss, R.F. (1974) Carbon dioxide in water and seawater: the solubility of a non-ideal gas. Mar. Chem. 2, 203-215.",
        doi="10.1016/0304-4203(74)90015-2", status="implemented", used_for="CO2 solubility and fugacity."),
    "WeissPrice1980": dict(
        cite="Weiss, R.F. and Price, B.A. (1980) Nitrous oxide solubility in water and seawater. Mar. Chem. 8, 347-359. Equation read from later software that cites it.",
        doi="", status="implemented", used_for="Water vapour pressure above seawater."),
    "SoliByrne2002": dict(
        cite="Soli, A.L. and Byrne, R.H. (2002) CO2 system hydration and dehydration kinetics and the equilibrium CO2/H2CO3 ratio in aqueous NaCl "
             "solution. Mar. Chem. 78(2-3), 65-73. Ratios read from the abstract.",
        doi="10.1016/S0304-4203(02)00010-5", status="implemented", used_for="Split of CO2* into CO2(aq) and H2CO3."),
    "Mucci1983": dict(
        cite="Mucci, A. (1983) The solubility of calcite and aragonite in seawater at various salinities, temperatures, and one atmosphere total "
             "pressure. Am. J. Sci. 283, 780-799. Equations read from the seacarb source code.",
        doi="10.2475/ajs.283.7.780", status="implemented", used_for="Solubility of calcite and aragonite in seawater."),
    "NOAACO2": dict(
        cite="NOAA Global Monitoring Laboratory. Trends in atmospheric carbon dioxide: global monthly mean, 425.14 ppm for September 2026. gml.noaa.gov/ccgg/trends/global.html",
        doi="", status="implemented", used_for="Default CO2 content of the air."),
}


def used(res, beaker, cores):
    """Sources that supplied an equation or a number for this result.
    cores: solver results from the models on show (one, or several in the side-by-side comparison).
    Returns ([(key, [what it supplied])], [(name, text)]): publications, then this app's own approximations."""
    import activity
    out, methods = {}, []

    def add(key, what):
        if key != "SoliByrne2002":
            what = what.replace("H2CO3", "CO2*")
        if key in REFERENCES and what not in out.setdefault(key, []):
            out[key].append(what)
    L, S = beaker.locker.data, beaker.store.data
    names = {"H2BO3-": "borate", "SO4-2": "sulfate"}
    for r in cores:
        it = activity.interactions(r["model"], r["molality"], r["charges"], r["conj"], beaker._own_pitzer())
        if r["model"] == "Davies":
            add("Davies1962", "Davies equation")
        elif r["model"] == "SIT":
            add("NEA2020", "SIT equation")
            for c, a, v, src, kind in it["pairs"]:
                if src:
                    add(src, f"SIT constant for {c} with {a}" + (" (borrowed from a similar ion pair)" if kind == "similar" else ""))
        else:
            add("Pitzer1991", "Pitzer equations")
            if it["etheta"]:
                add("Pitzer1975", "mixing of like-charged ions with different charges")
            n0 = len(out)
            for c, a, v, src, kind in it["pairs"]:
                if src:
                    add(src, f"Pitzer constants for {c} with {a}")
            for g in it["theta"] + it["psi"] + it["lambda"]:
                add(g[-1], "Pitzer mixing term for " + ", ".join(g[:-2]))
            if it["pairs"]:
                add("Pytzer", "transcription of the Pitzer constants")
    sp = {x["species"]: x["mol/kg water"] for x in res["species"]}
    warm = abs(res["T"] - 25) > 0.05
    for name, n in beaker.acids.items():
        if n <= 0:
            continue
        a, tot = L["acids"][name], n / res["water_kg"]
        for k, st in enumerate(a["steps"]):
            if min(sp.get(a["members"][k]["id"], 0), sp.get(a["members"][k + 1]["id"], 0)) < 1e-6 * tot:
                continue                                  # this step plays no part here
            lab = f"{name}" + (f", pKa{k + 1}" if len(a["steps"]) > 1 else ", pKa")
            if st.get("pKa_ref"):
                add(st["pKa_ref"], lab)
            if warm and st.get("dH_ref"):
                add(st["dH_ref"], f"{lab} at {res['T']:.1f} \u00b0C")
        for p in a.get("polymers", []):
            if p.get("ref") and sp.get(p["id"], 0) * p["n"] > 1e-6 * tot:
                add(p["ref"], f"formation constant of {p['id']}")
    if sp.get("MgCO3", 0) > 0:
        add("Plummer1988", "MgCO3 ion pair")
    if sp.get("CaCO3", 0) > 0:
        add("PlummerBusenberg1982", "CaCO3 ion pair")
    if res.get("saturation"):
        add("PlummerBusenberg1982", "solubility constants of calcite and aragonite")
        if res["saturation"]["factor"]:
            add("Mucci1983", "solubility of calcite and aragonite in seawater")
    if sp.get("H2CO3", 0) > 0:
        add("SoliByrne2002", "split of CO2* into CO2(aq) and H2CO3")
    k = {i: (S["ions"][i]["lambda0"] or 0) * m for i, m in sp.items() if i in S["ions"]}
    tk = sum(k.values()) or 1
    for i, v in sorted(k.items(), key=lambda kv: -kv[1]):
        if v / tk > 1e-3 and S["ions"][i].get("ref"):
            add(S["ions"][i]["ref"], f"conductivity of {i}")
    for n in dict.fromkeys(x["compound"] for x in res["adds"]):
        c = S["compounds"].get(n, {})
        if c.get("dH_soln_kJ") is not None and c.get("dH_ref"):
            add(c["dH_ref"], f"heat of solution of {n}")
    if any(k == "water" and abs(q) > 0.01 for x in res["adds"] for k, _, q in x["rxn"]["parts"]):
        add("CODATA1989", "heat of forming water from H\u207a and OH\u207b")
    add("UNESCO1983", "density of pure water")
    f = res.get("fill")
    if f and f["S"] > 0:
        if f.get("co2"):
            add("Millero2008", "seawater composition")
        else:
            add("WatersMillero2013", "seawater composition")
        add("PSS78", "salinity and conductivity of the starting seawater, at the temperature last set")
        if f["S"] < 2:
            add("Hill1986", "salinity below 2")
    if res.get("air"):
        import air_co2
        add("Weiss1974", "CO2 solubility and fugacity")
        add("WeissPrice1980", "water vapor pressure")
        if res["air"]["ppm"] == air_co2.AIR_PPM:
            add("NOAACO2", "CO2 content of the air")
    methods.append(("Conductivity", "Ion conductivities are added up, then corrected with a curve fitted to NaCl and 2 % per \u00b0C. Rough in acids and concentrated solutions."))
    methods.append(("Solution density", "Pure water plus 0.75 kg/m\u00b3 for each gram of solute per kg of solution, whatever the solute."))
    if res["adds"]:
        methods.append(("Temperature", "Heat balance with no heat loss, reaction heats from the species before and after, and an approximate heat capacity."))
    methods.append(("Water autoionization", "pKw = 4470.99/T \u2212 6.0875 + 0.01706 T. The original source of this fit has not been confirmed."))
    methods.append(("Debye\u2013H\u00fcckel slope", "A curve through standard values at 0, 25 and 50 \u00b0C."))
    return [(key, v) for key, v in out.items()], methods


def bibliography(statuses=("implemented", "validated", "consulted", "planned")):
    """Plain-text bibliography, grouped by how each paper is used."""
    out = []
    for st in statuses:
        items = [(k, v) for k, v in REFERENCES.items() if v["status"] == st]
        if items:
            out.append(f"== {st} ==")
            for k, v in items:
                doi = f" doi:{v['doi']}" if v["doi"] else ""
                out.append(f"[{k}] {v['cite']}{doi}\n    Used for: {v['used_for']}")
    return "\n".join(out)


def cite_for(source_text):
    """Return reference keys whose key or author-year appears in a locker record's 'source' string."""
    s = source_text.lower().replace(" ", "")
    return [k for k in REFERENCES if k.lower() in s]


if __name__ == "__main__":
    print(bibliography())
