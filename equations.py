"""Equation documentation for a result.

build_tree(result) returns (nodes, roots). Each node has:
  name    - short title
  why     - one-paragraph plain-language purpose (shown as a hover bubble and in the text report)
  eq      - list of equation lines
  legend  - list of (symbol, meaning, units or value)
  needs   - ids of 'feeder' equations whose output this one uses
  value   - this result's numbers, taken from the solver's own trace
Roots are the quantities you read off the screen. They are sorted from simplest to most complex
(by how many feeder equations sit beneath them); feeders are indented under the equation that uses them.
A feeder that was already shown under an earlier equation appears as a one-line pointer.
"""
import co2_star
import html


def _tv(trace, name):
    for n, eq, val in trace:
        if n == name:
            return val
    return ""


def _N(name, why, eq, legend, needs=(), value="", note=""):
    return {"name": name, "why": why, "eq": list(eq), "legend": list(legend), "needs": list(needs),
            "value": value, "note": note}



W = "https://en.wikipedia.org/wiki/"
WIKI = {
    "totals": [("Mole (unit)", "Mole_(unit)"), ("Molar mass", "Molar_mass"), ("Molality", "Molality")],
    "density": [("Density", "Density"), ("Molar concentration", "Molar_concentration")],
    "ionic_strength": [("Ionic strength", "Ionic_strength")],
    "kw": [("Self-ionization of water", "Self-ionization_of_water")],
    "conc": [("Molar concentration", "Molar_concentration"), ("Molality", "Molality")],
    "lambda0": [("Molar conductivity", "Molar_conductivity")],
    "r_I": [("Molar conductivity", "Molar_conductivity"), ("Conductivity (electrolytic)", "Solution_conductivity")],
    "conductivity": [("Conductivity (electrolytic)", "Solution_conductivity")],
    "pss78": [("Salinity", "Salinity")],
    "debye_A": [("Debye\u2013H\u00fcckel theory", "Debye%E2%80%93H%C3%BCckel_theory")],
    "gamma_davies": [("Davies equation", "Davies_equation"), ("Activity coefficient", "Activity_coefficient")],
    "pka": [("Acid dissociation constant", "Acid_dissociation_constant"), ("Van 't Hoff equation", "Van_%27t_Hoff_equation")],
    "polymer": [("Molybdate", "Molybdate"), ("Polyoxometalate", "Polyoxometalate")],
    "mass_action": [("Acid dissociation constant", "Acid_dissociation_constant"), ("Thermodynamic activity", "Thermodynamic_activity")],
    "charge_balance": [("Chemical equilibrium", "Chemical_equilibrium"),
                       ("Pauling's principle of electroneutrality", "Pauling%27s_principle_of_electroneutrality")],
    "temperature": [("Adiabatic process", "Adiabatic_process"), ("Heat capacity", "Heat_capacity")],
    "heat": [("Enthalpy of solution", "Enthalpy_of_solution"), ("Enthalpy of neutralization", "Enthalpy_of_neutralization")],
    "cp": [("Heat capacity", "Heat_capacity")],
    "pH": [("pH", "PH"), ("Thermodynamic activity", "Thermodynamic_activity")],
    "aphi": [("Pitzer equations", "Pitzer_equations"), ("Debye\u2013H\u00fcckel theory", "Debye%E2%80%93H%C3%BCckel_theory")],
    "dh_F": [("Pitzer equations", "Pitzer_equations")],
    "binary": [("Pitzer equations", "Pitzer_equations")],
    "mixing": [("Pitzer equations", "Pitzer_equations")],
    "gamma_sit": [("Specific ion interaction theory", "Specific_ion_interaction_theory"), ("Activity coefficient", "Activity_coefficient")],
    "gamma_pitzer": [("Pitzer equations", "Pitzer_equations"), ("Activity coefficient", "Activity_coefficient")],
    "osmotic": [("Osmotic coefficient", "Osmotic_coefficient")],
    "aw": [("Water activity", "Water_activity")],
    "k_hso4": [("Sulfate / bisulfate", "Bisulfate"), ("Acid dissociation constant", "Acid_dissociation_constant")],
    "s_balance": [("Sulfate / bisulfate", "Bisulfate")],
    "pH_total": [("pH", "PH")],
}

T_K = ("T", "temperature", "K  (T = t/°C + 273.15)")
R_ = ("R", "gas constant", "8.314462618 J mol⁻¹ K⁻¹")


def build_tree(res):
    tr = res["trace"]
    pitzer = res["model"] == "Pitzer"
    seawater = bool(res.get("fill") and res["fill"].get("S", 0) > 0)
    totals = ", ".join(f"{k} {v:.4g}" for k, v in res["totals"].items())
    N = {}

    N["totals"] = _N(
        "Amounts in the beaker",
        "Turns what you weighed or measured into moles of each ion or acid system per kg of water. Every later "
        "equation starts from these totals.",
        ["n = m × assay / M          (solid or reagent weighed)",
         "n = c_stock × V_added      (stock solution added by volume)",
         "m_total,i = n_i / w            (mol per kg of water)"],
        [("n", "moles of compound added", "mol"), ("m", "mass of product weighed (or V × reagent density)", "g"),
         ("assay", "mass fraction of the named formula in the product", "0–1"), ("M", "molar mass of the formula", "g/mol"),
         ("c_stock, V_added", "stock molarity and volume added", "mol/L, L"),
         ("w", "mass of water in the beaker", "kg"), ("m_total,i", "total of ion or acid system i", "mol/kg")],
        value=totals)

    N["density"] = _N(
        "Volume and density",
        "Gives the solution volume you see in the beaker and converts molal (per kg water) to molar (per litre).",
        ["ρ = ρ_w(T) + 0.00075 × (g dissolved per kg solution)", "V = (m_water + m_solute) / ρ"],
        [("ρ", "solution density (approximation)", "g/mL"),
         ("ρ_w(T)", "pure-water density, UNESCO polynomial", "g/mL"),
         ("0.00075", "empirical density increase per g/kg dissolved (rough, for any salt)", "g/mL per g/kg"),
         ("V", "solution volume", "mL")],
        value=_tv(tr, "Volume"))

    N["ionic_strength"] = _N(
        "Ionic strength",
        "Measures how crowded the solution is with charge. Activity coefficients are functions of it, so it is "
        "needed before activities (and pH) can be found. It is iterated together with the species amounts.",
        ["I = ½ Σ m_i z_i²", "I (mol/L) = I × w / V"],
        [("I", "ionic strength", "mol/kg water"), ("w / V", "kg of water per litre of solution", "kg/L"), ("m_i", "molality of ion i", "mol/kg"), ("z_i", "charge of ion i", "—")],
        value=_tv(tr, "Ionic strength"))

    N["kw"] = _N(
        "Water autoionization",
        "Fixes how much H⁺ and OH⁻ water supplies, so the solver can find pH when little else is present.",
        ["a_H × a_OH = K_w",
         "pK_w = 4470.99 / T − 6.0875 + 0.01706 T"],
        [("a_H, a_OH", "activities of H⁺ and OH⁻", "—"), ("K_w", "water ion product", "—"), T_K],
        value=_tv(tr, "Water autoionization"),
        note="The source of this pK_w fit has not been confirmed; check before research use.")

    N["conc"] = _N(
        "Species concentrations",
        "Converts each species from mol per kg of water to mol per litre of solution, the units used for "
        "conductivity and most lab work, and to mg per litre, the usual unit in water analysis.",
        ["c_i = m_i × w / V", "mass conc._i = c_i × M_i × 1000"],
        [("c_i", "molarity of species i", "mol/L"), ("m_i", "molality of species i", "mol/kg"),
         ("w", "kg of water", "kg"), ("V", "solution volume", "L"),
         ("mass conc._i", "mass of species i per litre of solution", "mg/L"), ("M_i", "molar mass of the whole species", "g/mol")],
        needs=["density", "charge_balance"],
        note="Mass concentration is for the whole species, so phosphate is as PO₄, not as P. It is not the amount by which the species "
             "raises the solution density, because dissolved ions also displace some water.")

    N["lambda0"] = _N(
        "Limiting ionic conductivities",
        "How well each ion carries current at infinite dilution. Their sum, weighted by concentration, gives the "
        "starting conductivity.",
        ["κ₀ = Σ λ₀,i × c_i"],
        [("κ₀", "conductivity with no ion-interaction correction", "mS/cm"),
         ("λ₀,i", "limiting molar conductivity of ion i, from the chemical locker", "S cm² mol⁻¹"),
         ("c_i", "molarity of ion i", "mol/L")],
        needs=["conc"])

    N["r_I"] = _N(
        "Ion-interaction correction",
        "Ions slow each other down as concentration rises, so real conductivity is below the dilute-limit sum.",
        ["r(I) = 1 − 0.6565 √I / (1 + 1.045 √I)"],
        [("r", "correction factor (floored at 0.15)", "—"), ("I", "ionic strength", "mol/kg")],
        needs=["ionic_strength"],
        note="Empirical fit to NaCl by this app, not a published model.")

    cond_needs = ["lambda0", "r_I"]
    cond_eq = ["κ = κ₀ × r(I) × [1 + 0.02 (t − 25)]" + (" × f_cal" if seawater else "")]
    cond_leg = [("κ", "conductivity", "mS/cm"), ("t", "temperature", "°C"),
                ("0.02", "approximate temperature coefficient per °C", "1/°C")]
    if seawater:
        cond_leg.append(("f_cal", "factor that makes the model match PSS-78 for the starting seawater at the temperature last set", "—"))
        cond_needs.append("pss78")
        N["pss78"] = _N(
            "Practical Salinity Scale 1978",
            "Standard link between conductivity and salinity for seawater-proportion mixtures. It sets the 0–40 "
            "salinity input and calibrates the conductivity of the starting fill.",
            ["S = Σ a_k R_t^(k/2) + [(t − 15) / (1 + 0.0162 (t − 15))] Σ b_k R_t^(k/2)",
             "R_t = C(S,t) / [C(35,15,0) × r_t(t)]"],
            [("S", "practical salinity", "—"), ("C(S,t)", "conductivity at salinity S and temperature t", "mS/cm"),
             ("C(35,15,0)", "standard seawater conductivity", "42.914 mS/cm"),
             ("a_k, b_k, r_t(t)", "PSS-78 polynomial coefficients (Hill et al. 1986 extension below S = 2)", "see pss78.py")])
    N["conductivity"] = _N(
        "Conductivity", "The number a conductivity probe would read at this temperature (approximate).",
        cond_eq, cond_leg, needs=cond_needs, value=_tv(tr, "Conductivity"))

    model = res["model"]
    N["aphi"] = _N(
        "Debye–Hückel osmotic slope",
        "Strength of long-range ion attraction in water at this temperature. All three activity models start from it.",
        ["A_φ(T) = 0.3915 + 6.7×10⁻⁴ (T − 298.15) + 3.12×10⁻⁶ (T − 298.15)²"],
        [("A_φ", "osmotic Debye–Hückel slope", "kgᵒ·⁵ mol⁻°·⁵"), T_K])
    if not pitzer:
        N["debye_A"] = _N(
            "Debye–Hückel slope",
            "The same slope written for base-10 logarithms.",
            ["A = 3 A_φ / ln 10"],
            [("A", "Debye–Hückel slope", "kgᵒ·⁵ mol⁻°·⁵")], needs=["aphi"])
    if model == "Davies":
        N["gamma"] = _N(
            "Activity coefficients (Davies)",
            "Corrects concentrations to effective concentrations (activities). Uses only the charge and the ionic strength, so all ions of the "
            "same charge get the same value. Good in dilute solutions; unreliable above about 0.5 mol/kg.",
            ["log₁₀ γ_i = −A z_i² [ √I / (1 + √I) − 0.3 I ]", "neutral species: γ = 1"],
            [("γ_i", "activity coefficient of ion i", "—"), ("A", "Debye–Hückel slope", "—"),
             ("z_i", "charge", "—"), ("I", "ionic strength", "mol/kg")],
            needs=["debye_A", "ionic_strength"])
    elif model == "SIT":
        N["sit_eps"] = _N(
            "Ion-interaction constants (SIT)",
            "One constant for each cation with each anion. Where none is published, the value of a similar ion is borrowed, or zero is used.",
            ["ε(cation, anion)"], [("ε", "specific ion interaction coefficient", "kg/mol")])
        N["gamma"] = _N(
            "Activity coefficients (SIT)",
            "Specific ion interaction theory: a long-range term like Davies, plus one constant for each pair of oppositely charged ions, so "
            "different ions get different values. Most useful up to about 3.5 mol/kg.",
            ["log₁₀ γ_i = −A z_i² √I / (1 + 1.5 √I) + Σ_k ε(i,k) m_k", "neutral species: γ = 1"],
            [("γ_i", "activity coefficient of ion i", "—"), ("A", "Debye–Hückel slope", "—"), ("z_i", "charge", "—"),
             ("I", "ionic strength", "mol/kg"), ("ε(i,k)", "interaction constant with each oppositely charged ion k", "kg/mol"), ("m_k", "molality of ion k", "mol/kg")],
            needs=["debye_A", "ionic_strength", "sit_eps"])
        N["aw"] = _N("Water activity", "Effective concentration of water, estimated from how much is dissolved.", ["ln a_w = −M_w Σm"],
                     [("a_w", "water activity", "—"), ("M_w", "molar mass of water", "0.018015 kg/mol"), ("Σm", "sum of all solute molalities", "mol/kg")])
    else:
        N["dh_F"] = _N(
            "Debye–Hückel term F",
            "Long-range electrostatic part of every Pitzer activity coefficient.",
            ["F = −A_φ [ √I/(1 + b√I) + (2/b) ln(1 + b√I) ] + Σ m_c m_a B′_ca"],
            [("F", "Debye–Hückel term", "—"), ("b", "fixed constant", "1.2"), ("A_φ", "osmotic slope", "—"),
             ("B′_ca", "ionic-strength derivative of B", "—")],
            needs=["aphi", "ionic_strength"], value=_tv(tr, "Debye-Hueckel term"))
        N["binary"] = _N(
            "Ion-pair (binary) interactions",
            "Short-range interactions between each cation and anion, taken from the locker.",
            ["B = β₀ + β₁ g(α₁√I) + β₂ g(α₂√I)",
             "g(x) = 2 [1 − (1 + x) e⁻ˣ] / x²", "C = Cφ / (2 √|z_M z_X|)"],
            [("β₀, β₁, β₂, Cφ", "binary parameters from the locker", "—"),
             ("α₁, α₂", "shape constants", "kgᵒ·⁵ mol⁻°·⁵")],
            needs=["ionic_strength"], value=_tv(tr, "Binary terms"))
        N["mixing"] = _N(
            "Mixing terms (θ, ψ)",
            "Corrections for interactions between like-charged ions (θ) and three-ion groups (ψ). Missing ones are "
            "set to zero and reported as warnings.",
            ["Φ_ij = θ_ij (+ E-θ terms for unlike charges)", "ψ_ijk used in the Σ m m ψ sums"],
            [("θ_ij", "like-charge pair parameter", "—"), ("ψ_ijk", "three-ion parameter", "—")],
            needs=["ionic_strength"])
        N["gamma"] = _N(
            "Activity coefficients (Pitzer)",
            "Effective concentration of each ion at high ionic strength, where Davies fails.",
            ["ln γ_M = z_M² F + Σ_a m_a (2B_Ma + Z C_Ma) + Σ_c m_c (2Φ_Mc + Σ_a m_a ψ_Mca)"
             " + ΣΣ m_a m_a′ ψ_Maa′ + |z_M| ΣΣ m_c m_a C_ca",
             "ln γ_X: same form with cations and anions exchanged"],
            [("γ_M, γ_X", "cation and anion activity coefficients", "—"), ("Z", "Σ m_i |z_i|", "mol/kg"),
             ("m_c, m_a", "cation, anion molalities", "mol/kg")],
            needs=["dh_F", "binary", "mixing", "ionic_strength"],
            value=_tv(tr, "Pitzer cation") + " | " + _tv(tr, "Pitzer anion"))
        N["osmotic"] = _N(
            "Osmotic coefficient",
            "Measures how far the solvent departs from ideal; it is the route to the water activity.",
            ["φ − 1 = (2 / Σm) [ −A_φ I^1.5 / (1 + b√I) + Σ m_c m_a (B^φ + Z C) + … ]"],
            [("φ", "osmotic coefficient", "—"), ("Σm", "sum of all solute molalities", "mol/kg"), ("B^φ", "osmotic form of B", "—")],
            needs=["aphi", "binary", "mixing", "ionic_strength"], value=_tv(tr, "Osmotic coefficient"))
        N["aw"] = _N(
            "Water activity",
            "Effective concentration of water; it enters the water autoionization constant at high ionic strength.",
            ["ln a_w = −φ M_w Σm"],
            [("a_w", "water activity", "—"), ("M_w", "molar mass of water", "0.018015 kg/mol"), ("φ", "osmotic coefficient", "—")],
            needs=["osmotic"], value=_tv(tr, "Water activity"))
    if model != "Davies":
        N["kw"]["eq"] = ["a_H × a_OH = K_w × a_w", "pK_w = 4470.99 / T − 6.0875 + 0.01706 T"]
        N["kw"]["legend"].append(("a_w", "water activity", "—"))
        N["kw"]["needs"] = ["aw"]
    N["pka"] = _N(
        "Temperature dependence of pKₐ",
        "Acid constants change with temperature; this shifts them from 25 °C to the beaker temperature.",
        ["pK(T) = pK₂₅ + ΔH / (R ln 10) × (1/T − 1/298.15)"],
        [("pK₂₅", "acid constant at 25 °C (locker)", "—"), ("ΔH", "enthalpy of dissociation (locker)", "J/mol"), R_, T_K],
        value=_tv(tr, "Temperature dependence of pKa"))
    N["mass_action"] = _N(
        "Acid–base speciation",
        "Splits each acid (phosphate, acetate, carbonate…) into its protonation forms at the current pH.",
        ["a_H × a_(k+1) / a_k = K_k", "m_(k+1) / m_k = K_k γ_k / (a_H γ_(k+1))",
         "m_k = m_total × α_k   (α_k from the products of the ratios)"],
        [("K_k", "k-th acid constant at T", "—"), ("a_H", "H⁺ activity", "—"),
         ("γ_k", "activity coefficient of form k", "—"), ("α_k", "fraction in form k", "—"),
         ("m_total", "total of that acid system", "mol/kg")],
        needs=["pka", "gamma", "totals"], value=_tv(tr, "Mass action for each acid step"))
    if any(s_.get("polymers") for s_ in res["calc"]["systems"]):
        N["polymer"] = _N(
            "Polynuclear species (molybdate)",
            "Molybdate condenses into larger ions such as heptamolybdate as the solution gets more acidic or more concentrated. "
            "These formation equilibria set how much of the total molybdenum is monomer and how much is polymer.",
            ["n MoO₄²⁻ + h H⁺ ⇌ species + water,   β = a_species / (a_MoO₄ⁿ a_Hʰ)",
             "m_species = β a_MoO₄ⁿ a_Hʰ / γ_species",
             "m_Mo,total = m_monomers + Σ n_j m_j   (solved for the free monomer)"],
            [("β", "overall formation constant at 25 °C, I = 0 (locker)", "—"),
             ("n", "number of molybdenum atoms in the species", "—"), ("h", "number of H⁺ consumed", "—"),
             ("a_MoO₄", "activity of the MoO₄²⁻ monomer", "—"), ("a_H", "H⁺ activity", "—"),
             ("m_Mo,total", "total molybdenum added", "mol/kg")],
            needs=["pka", "gamma", "totals"], value=_tv(tr, "Polynuclear species"),
            note="No temperature dependence is applied to β. Davies is unreliable for 5-/6- ions above I ~ 0.1, so results for "
                 "concentrated molybdate reagents are rough.")
        N["mass_action"]["needs"].append("polymer")
    if any(res["calc"]["molality"].get(p, 0) > 0 for p in ("MgCO3", "CaCO3")):
        N["ion_pair"] = _N(
            "Carbonate ion pairs",
            "Some carbonate is held by magnesium and calcium as dissolved, uncharged pairs. These are not solids: each is two ions staying together in the water. This lowers free CO₃²⁻ and so lowers the pH.",
            ["Mg²⁺ + CO₃²⁻ ⇌ MgCO₃⁰(aq),   K = a_MgCO3 / (a_Mg a_CO3)   (same for Ca)"],
            [("K", "formation constant at the beaker temperature", "—"), ("a", "activity", "—")], needs=["gamma", "totals"])
        N["mass_action"]["needs"].append("ion_pair")
    sat = res.get("saturation")
    if sat:
        N["saturation"] = _N(
            "Calcium carbonate saturation (Ω)",
            "Shows whether solid CaCO₃ would tend to form. Above 1 the solid could form; below 1 it would dissolve; at 1 it is in balance. "
            "The app never forms a solid, so Ω does not change any other number.",
            ["Ω = a_Ca a_CO3 / Ksp"] + (["in seawater:  Ω = f a_Ca a_CO3 / Ksp"] if sat["factor"] else []),
            [("a_Ca, a_CO3", "activities of free Ca²⁺ and CO₃²⁻", "—"), ("Ksp", "solubility constant of calcite or aragonite at the beaker temperature", "—")]
            + ([("f", "factor that makes the starting seawater match the solubility measured in seawater", "—")] if sat["factor"] else []), needs=["gamma"],
            note="Calcite and aragonite are two crystal forms of CaCO₃. Aragonite dissolves more easily, so its Ω is lower. "
                 "Even well above 1, crystals can take a very long time to start.")
        W_sat = [f"a_Ca a_CO3 = {sat['iap']:.4g}"] + [
            "Ω %s = %s%.4g / 10^(%.3f) = %.3g" % (k, "%.3f × " % sat["factor"][k] if sat["factor"] else "", sat["iap"], sat["log_K"][k], v) for k, v in sat["omega"].items()]
    if res.get("air"):
        N["air_co2"] = _N(
            "Carbon dioxide from the air",
            "Water left open to the air takes up or loses CO₂ until its dissolved CO₂ matches the air. That fixes the dissolved CO₂. The other ions "
            "do not change, so they then fix the total carbon and the pH.",
            ["p_CO2 = x (1 − p_H2O)", "f_CO2 = p_CO2 exp[(B + 2δ) / RT]", "m_CO2 = K₀(T, S) f_CO2 / (1 − S/1000)",
             "alkalinity = m_Na + m_K + 2 (m_Mg + m_Ca + m_Sr) − m_Cl − m_Br − 2 m_SO4 − m_F"],
            [("x", "CO₂ in dry air", "mole fraction"), ("p_H2O", "water vapor pressure above seawater", "atm"), ("p_CO2, f_CO2", "partial pressure and fugacity of CO₂", "atm"),
             ("B, δ", "virial coefficients of CO₂ and of CO₂ in air", "cm³/mol"), ("K₀", "CO₂ solubility at that temperature and salinity", "mol/(kg atm)"),
             ("m_CO2", "dissolved CO₂, CO2*(aq)", "mol/kg water"), ("total ions", "used in the alkalinity (free plus bound)", "mol/kg water")],
            needs=[], note="The beaker is open, so this is repeated after every change. S is taken as the grams dissolved per kg when the beaker did not start as seawater."
            if res["open_air"] else "These numbers are for the last time the beaker was open. It is sealed now, so no CO₂ moves in or out.")
        N["totals"]["needs"] = list(N["totals"]["needs"]) + ["air_co2"]
    N["charge_balance"] = _N(
        "Charge balance",
        "The solution is electrically neutral. This single condition determines the free H⁺ (hence pH).",
        ["Σ z_i m_i = 0   (including m_H and m_OH)"],
        [("z_i", "charge of species i", "—"), ("m_i", "molality of species i", "mol/kg")],
        needs=["mass_action", "kw", "totals"], value=_tv(tr, "Charge balance"),
        note="Solved for log₁₀ m_H with Brent's method; activity coefficients re-iterated until stable. "
             "(The linked Pauling page is about charge on atoms in ionic structures, a related but different idea.)")
    N["pH"] = _N(
        "pH",
        "Acidity on the activity scale. In dilute solutions it is close to what an electrode calibrated with ordinary buffers reads. In seawater it depends on the "
        "model, so the total scale is used there.",
        ["a_H = m_H × γ_H", "pH = −log₁₀ a_H"],
        [("a_H", "H⁺ activity", "—"), ("m_H", "free H⁺ molality", "mol/kg"), ("γ_H", "H⁺ activity coefficient", "—")],
        needs=["charge_balance", "gamma"], value=_tv(tr, "pH"))
    roots = ["density", "conc", "pH", "conductivity"] + (["saturation"] if sat else [])
    if res.get("pH_total") is not None:
        N["pH_total"] = _N(
            "pH (total scale)",
            "Counts H⁺ bound as HSO₄⁻ as well, the convention used in seawater work. It uses concentrations only (no activity "
            "coefficient), so it also differs from the activity pH by log γ_H.",
            ["pH_T = −log₁₀ [(m_H + m_HSO4) (1 − w)]"],
            [("pH_T", "pH on the total scale", "—"), ("m_H", "free H⁺ molality", "mol/kg"), ("m_HSO4", "bisulfate molality", "mol/kg"),
             ("w", "mass fraction of dissolved solids; converts per kg of water to per kg of solution", "—")],
            needs=["charge_balance"])
        roots.append("pH_total")
    if (res.get("fill") or {}).get("S", 0) > 0:
        w = ("w", "mass fraction of dissolved solids; converts per kg of water to per kg of solution", "—")
        N["pH_free"] = _N("pH (free scale)", "Counts only free H⁺, as a concentration.", ["pH_F = −log₁₀ [m_H (1 − w)]"],
                          [("pH_F", "pH on the free scale", "—"), ("m_H", "free H⁺ molality", "mol/kg"), w], needs=["charge_balance"])
        N["pH_sws"] = _N("pH (seawater scale)", "Counts free H⁺ plus H⁺ held by sulfate and by fluoride.", ["pH_SWS = −log₁₀ [(m_H + m_HSO4 + m_HF) (1 − w)]"],
                         [("pH_SWS", "pH on the seawater scale", "—"), ("m_H, m_HSO4, m_HF", "molalities of H⁺, bisulfate and hydrogen fluoride", "mol/kg"), w], needs=["charge_balance"])
        roots += ["pH_free", "pH_sws"]

    if res.get("adds"):
        _thermal(N, res, roots, pitzer)
    star = co2_star.parts(res)
    if star:
        N["co2_star"] = _N(
            "Components of dissolved CO₂",
            "CO₂* is all the uncharged dissolved CO₂: CO₂(aq) plus true carbonic acid, H₂CO₃. The two are hard to tell apart, so the CO₂ solubility and "
            "pKa1 are defined for their sum. Splitting it does not change the pH.",
            ["[CO₂*] = [CO₂(aq)] + [H₂CO₃]", "K_D = [CO₂(aq)] / [H₂CO₃]", "[H₂CO₃] = [CO₂*] / (1 + K_D)"],
            [("[CO₂*]", "uncharged dissolved CO₂ from the solver", "mol/kg"), ("K_D", "dehydration ratio at the beaker temperature", "—")], needs=[],
            note="K_D was measured in 0.65 molal NaCl from 15 to 32.5 °C. It is held at the nearest value outside that range, and is approximate at other salt levels.")
        N["mass_action"]["needs"] = list(N["mass_action"]["needs"]) + ["co2_star"]
    _worked(N, res, pitzer)
    for n in N.values():                       # show the solver's id for CO2* the way the species table does
        if isinstance(n.get("worked"), list):
            n["worked"] = [x.replace("H2CO3", "CO2*(aq)") for x in n["worked"]]
    if sat:
        N["saturation"]["worked"] = W_sat
    if star:
        k, t, x = star["KD"], star["total"], star["rows"][1]["mol/kg water"]
        N["co2_star"]["worked"] = [f"K_D({res['T']:.1f} °C) = {k:.0f}" + ("   (nearest measured temperature)" if star["outside"] else ""),
                                   f"[H₂CO₃] = {t:.4g} / (1 + {k:.0f}) = {x:.4g} mol/kg", f"[CO₂(aq)] = {t:.4g} − {x:.4g} = {t - x:.4g} mol/kg"]

    def size(i, seen=None):
        seen = set() if seen is None else seen
        if i in seen:
            return 0
        seen.add(i)
        return 1 + sum(size(c, seen) for c in N[i]["needs"])
    roots = sorted(roots, key=lambda r: (size(r), roots.index(r)))
    for i, n in N.items():
        key = {"Pitzer": "gamma_pitzer", "SIT": "gamma_sit"}.get(model, "gamma_davies") if i == "gamma" else i
        n["wiki"] = [(lab, W + path) for lab, path in WIKI.get(key, [])]
    return N, roots


def _thermal(N, res, roots, pitzer):
    N["cp"] = _N(
        "Heat capacity of the solution",
        "How much heat it takes to warm 1 g of the solution by 1 K. Salty solutions warm a little faster than pure water.",
        ["c_p = 4.18 − 5.4 × w_dissolved"],
        [("c_p", "specific heat capacity of the solution", "J g⁻¹ K⁻¹"),
         ("w_dissolved", "mass fraction of dissolved solute", "g/g")],
        note="Rough linear fit (about 3.99 for seawater); beaker, stir bar and probe heat capacities are ignored.")
    N["heat"] = _N(
        "Heat released or absorbed by each addition",
        "Dissolving a chemical releases or absorbs heat, and so does every H⁺ that moves from one species to another. This is the energy that changes the temperature.",
        ["q = n × ΔH_soln + q_reactions", "q_reactions = Σ (n_after − n_before − n_added) × h"],
        [("q", "heat released (negative = released, warms the solution)", "kJ"), ("n", "moles of the chemical added", "mol"),
         ("ΔH_soln", "heat of solution of the product as supplied, into water (rough, from memory, in the compound store)", "kJ/mol"),
         ("h", "heat of forming a species from the fully protonated acid: the sum of its ionization heats; +55.8 for OH⁻, 0 for H⁺", "kJ/mol"),
         ("n_added", "the chemical in the form it is written in, before it reacts", "mol")],
        note="Heats of solution depend on concentration; one value per chemical is used here. Treat the result as a best guess.")
    N["temperature"] = _N(
        "Solution temperature (adiabatic estimate)",
        "Temperature after each addition, assuming no heat exchange with the room and every addition starting at the beaker's starting temperature.",
        ["ΔT = − q × 1000 / (m × c_p)", "T = T_before + ΔT"],
        [("ΔT", "temperature change for this addition", "K"), ("q", "heat of the addition", "kJ"),
         ("m", "total solution mass after the addition", "g"), ("c_p", "heat capacity", "J g⁻¹ K⁻¹")],
        needs=["heat", "cp"])
    roots.append("temperature")
    for k in ("density", "kw", "debye_A", "aphi", "pka", "k_hso4"):
        if k in N:
            N[k]["needs"] = list(N[k]["needs"]) + ["temperature"]


def _top(pairs, k=6):
    pairs = sorted(pairs, key=lambda p: -abs(p[0]))
    return pairs[:k], len(pairs) - min(k, len(pairs))


def _worked(N, res, pitzer):
    """Attach 'worked' lines (the user's own numbers substituted into each equation) to the nodes."""
    import math
    c = res.get("calc")
    if not c:
        return
    g = lambda x: f"{x:.4g}"
    W = {}
    w, V, T, TK = c["w_kg"], c["V_mL"], c["T"], c["T_K"]
    m, z, gam, I = c["molality"], c["charges"], c["gamma"], c["I"]

    adds = res.get("adds", [])
    L = [a["calc"] + f"   ({a['compound']})" for a in adds[-6:]]
    if len(adds) > 6:
        L.insert(0, f"(last 6 of {len(adds)} additions shown)")
    L += [f"m_total({k}) = {v * w:.4g} mol / {w:.4g} kg = {v:.4g} mol/kg" for k, v in res["totals"].items()]
    W["totals"] = L or ["No chemicals added yet."]

    tot_g = c["water_g"] + c["dissolved_g"]
    W["density"] = [f"ρ_w({T:.2f} °C) = {c['rho_w']:.5f} g/mL",
                    f"g dissolved per kg solution = {c['dissolved_g']:.4g} g / {tot_g / 1000:.4g} kg = {c['frac'] * 1000:.4g}",
                    f"ρ = {c['rho_w']:.5f} + 0.00075 × {c['frac'] * 1000:.4g} = {c['rho']:.5f} g/mL",
                    f"V = ({c['water_g']:.4g} + {c['dissolved_g']:.4g}) g / {c['rho']:.5f} g/mL = {V:.5g} mL"]

    terms = [(0.5 * m[i] * z.get(i, 0) ** 2, i) for i in m if z.get(i, 0) and m[i] > 1e-12]
    top, rest = _top(terms)
    W["ionic_strength"] = ["I = ½ [ " + " + ".join(f"{m[i]:.4g}×({z[i]:+d})²" for _, i in top)
                           + (f" + {rest} smaller terms" if rest else "") + f" ] = {I:.4g} mol/kg",
                           f"I (mol/L) = {I:.4g} × {res['water_kg']:.4g} / {res['volume_mL'] / 1000:.5g} = {res['I_molar']:.4g} mol/L"]

    a_, b_, c_ = 4470.99 / TK, -6.0875, 0.01706 * TK
    pKw = a_ + b_ + c_
    W["kw"] = [f"T = {T:.2f} + 273.15 = {TK:.2f} K",
               f"pK_w = {a_:.4f} − 6.0875 + {c_:.4f} = {pKw:.4f}", f"K_w = 10^(−{pKw:.4f}) = {10 ** -pKw:.4g}"]
    if res["model"] != "Davies" and c.get("a_w"):
        W["kw"].append(f"K_w × a_w = {10 ** -pKw:.4g} × {c['a_w']:.5f} = {10 ** -pKw * c['a_w']:.4g}")

    conc = c["conc"]
    tc, rest = _top([(conc[i], i) for i in conc])
    mg = {r["species"]: r["mass conc. (mg/L)"] for r in res["species"]}
    W["conc"] = [f"c({i}) = {m[i]:.4g} mol/kg × {w:.4g} kg / {V / 1000:.5g} L = {v:.4g} mol/L"
                 + (f"  →  × {mg[i] / v / 1000:.2f} g/mol × 1000 = {mg[i]:.4g} mg/L" if v > 0 and mg.get(i, math.nan) == mg.get(i) else "") for v, i in tc]
    if rest:
        W["conc"].append(f"(+ {rest} smaller species)")

    kt, rest = _top([(l * cc, i, l, cc) for i, l, cc in c["kappa_terms"]])
    W["lambda0"] = ["κ₀ = " + " + ".join(f"{l:g}×{cc:.3g}" for _, i, l, cc in kt)
                    + (f" + {rest} smaller terms" if rest else "") + f" = {c['kappa0']:.4g} mS/cm"]
    sI = math.sqrt(max(I, 0))
    W["r_I"] = [f"r = 1 − 0.6565 × √{I:.4g} / (1 + 1.045 × √{I:.4g}) = 1 − {0.6565 * sI:.4f} / {1 + 1.045 * sI:.4f} = {c['r_I']:.4f}"]
    W["conductivity"] = [f"κ = {c['kappa0']:.4g} × {c['r_I']:.4f} × [1 + 0.02 × ({T:.2f} − 25)] = "
                         f"{c['kappa0'] * c['r_I'] * c['tfac']:.4g}" + (f" × {c['kf']:.4f} (f_cal) = {c['kappa']:.4g}" if c['kf'] != 1 else "")
                         + " mS/cm"]
    f = res.get("fill")
    if "air_co2" in N:
        q = res["air"]
        W["air_co2"] = [f"p_H2O({q['T']:.2f} °C, S = {q['S']:g}) = {q['p_water']:.5f} atm",
                        f"p_CO2 = {q['ppm']:g}×10⁻⁶ × (1 − {q['p_water']:.5f}) = {q['p'] * 1e6:.2f}×10⁻⁶ atm;   f_CO2 = {q['f'] * 1e6:.2f}×10⁻⁶ atm",
                        f"m_CO2 = {q['K0']:.5f} × {q['f'] * 1e6:.2f}×10⁻⁶ / (1 − {q['S']:g}/1000) = {q['m'] * 1e6:.2f}×10⁻⁶ mol/kg",
                        (f"alkalinity = {q['alk'] * 1e3:.4f}×10⁻³ mol/kg water  →  " if q["alk"] else "") + f"total carbon = {q['total'] * 1e3:.4g}×10⁻³ mol/kg water"]
    if "pss78" in N and f:
        import pss78
        kp = pss78.conductivity(f["S"], c["T0"])
        W["pss78"] = [f"C({f['S']:g}, {c['T0']:.2f} °C) = {kp:.5g} mS/cm (PSS-78)",
                      f"model conductivity before calibration = {kp / c['kf']:.5g} mS/cm", f"f_cal = {kp:.5g} / {kp / c['kf']:.5g} = {c['kf']:.4f}"]

    import pitzer as _p
    Aphi, it, model = _p.A_phi(TK), c.get("inter") or {}, res["model"]
    W["aphi"] = [f"A_φ({TK:.2f} K) = 0.3915 + 6.7×10⁻⁴ × ({TK - 298.15:.2f}) + 3.12×10⁻⁶ × ({TK - 298.15:.2f})² = {Aphi:.5f}"]
    A = c["A"]
    W["debye_A"] = [f"A = 3 × {Aphi:.5f} / 2.30259 = {A:.4f}"]
    big = [i for _, i in _top([(m[i], i) for i in m if z.get(i, 0) and m[i] > 1e-12])[0]]
    if model == "Davies":
        W["gamma"] = []
        for i in big:
            lg = -A * z[i] ** 2 * (sI / (1 + sI) - 0.3 * I)
            W["gamma"].append(f"{i}: log₁₀ γ = −{A:.4f} × ({z[i]})² × [{sI:.4f}/(1 + {sI:.4f}) − 0.3 × {I:.4g}] = {lg:.4f}  →  γ = {10 ** lg:.4f}")
    elif model == "SIT":
        import activity
        W["sit_eps"] = [f"ε({ca}, {an}) = {v:g}" + {"published": "", "similar": "   (borrowed from a similar ion pair)", "none": "   (no value; zero used)"}[kind]
                        for ca, an, v, _, kind in it.get("pairs", [])]
        W["gamma"] = []
        for i in big:
            ks = [k for k in m if z.get(k, 0) * z[i] < 0 and m[k] > 1e-12]
            e = {k: activity.sit_eps(i, k)[0] if z[i] > 0 else activity.sit_eps(k, i)[0] for k in ks}
            dh = -A * z[i] ** 2 * sI / (1 + 1.5 * sI)
            su = sum(e[k] * m[k] for k in ks)
            t = " + ".join(f"({e[k]:g})({m[k]:.4g})" for k in sorted(ks, key=lambda k: -m[k])[:4])
            W["gamma"].append(f"{i}: log₁₀ γ = {dh:.4f} + [{t}{' + …' if len(ks) > 4 else ''}] = {dh:.4f} + ({su:.4f}) = {dh + su:.4f}  →  γ = {10 ** (dh + su):.4f}")
        sm = sum(m.values())
        W["aw"] = [f"ln a_w = −0.018015 × {sm:.4g} = {-0.018015 * sm:.6f}", f"a_w = {c['a_w']:.6f}"]
    else:
        part = -Aphi * (sI / (1 + 1.2 * sI) + (2 / 1.2) * math.log(1 + 1.2 * sI))
        W["dh_F"] = [f"−A_φ [√I/(1 + 1.2√I) + (2/1.2) ln(1 + 1.2√I)] = −{Aphi:.5f} × [{sI:.4f}/(1 + {1.2 * sI:.4f}) + 1.6667 × {math.log(1 + 1.2 * sI):.4f}] = {part:.5f}",
                     f"F = {part:.5f} + (B′ and mixing sums) = {c['F']:.5f}"]
        W["binary"] = [f"{ca} with {an}: " + (f"β₀ = {v[0]:g}, β₁ = {v[1]:g}, β₂ = {v[2]:g}, Cφ = {v[3]:g}" if v else "no values in this app; zero used")
                       for ca, an, v, _, _ in it.get("pairs", [])]
        W["binary"].append("B and C are evaluated numerically from these inside the solver.")
        W["mixing"] = ([f"θ({i}, {j}) = {t:g}" for i, j, t, _ in it.get("theta", [])] + [f"ψ({i}, {j}, {k}) = {p:g}" for i, j, k, p, _ in it.get("psi", [])]
                       + [f"λ({i}, {j}) = {t:g}" for i, j, t, _ in it.get("lambda", [])]) or ["No mixing terms apply to the main species."]
        W["gamma"] = [f"γ({i}) = {gam[i]:.4f}   (ln γ = {math.log(gam[i]):.4f})" for i in big]
        sm = sum(m.values())
        W["osmotic"] = [f"Σm = {sm:.4g} mol/kg", f"φ = {c['phi']:.5f}"]
        W["aw"] = [f"ln a_w = −{c['phi']:.5f} × 0.018015 × {sm:.4g} = {-c['phi'] * 0.018015 * sm:.6f}", f"a_w = {c['a_w']:.6f}"]
    pk, ma = [], []
    for s_ in c["systems"]:
        for k, (p25, dh, pt) in enumerate(zip(s_["pK25"], s_["dH"], s_["pK_T"]), 1):
            pk.append(f"{s_['name']} step {k}: pK({T:.2f} °C) = {p25} + ({dh:g}×1000)/(8.3145×ln10) × (1/{TK:.2f} − 1/298.15) = {pt:.4f}")
        tot = s_["total"]
        ma.append(f"{s_['name']} (total {tot:.4g} mol/kg): " + ", ".join(f"{i} {m.get(i, 0):.4g} ({100 * m.get(i, 0) / tot:.1f}%)" for i in s_["ids"]))
    pl = []
    for s_ in c["systems"]:
        for p in s_.get("polymers", []):
            ref = s_["polymer_ref"]
            pl.append(f"{p['id']}: log β = {p['logb']:g} (n = {p['n']}, h = {p['h']});  m = {m.get(p['id'], 0):.4g} mol/kg")
    if pl:
        W["polymer"] = pl
    if "ion_pair" in N:
        from solver import ION_PAIR, log_K_pair
        W["ion_pair"] = [f"{show_id(p)}: log K({T:.1f} °C) = {log_K_pair(i, T):.3f};  m = {m[p]:.4g} mol/kg" for i, p in ION_PAIR.items() if m.get(p, 0) > 0]
    W["pka"] = pk or ["No weak acids present."]
    W["mass_action"] = ma or ["No weak acids present."]

    zt = sorted(((z[i] * m[i], i) for i in m if z.get(i, 0) and m[i] > 1e-12), key=lambda p: -abs(p[0]))
    total = sum(v for v, _ in zt)
    W["charge_balance"] = ["Σ z m = " + " + ".join(f"({z[i]:+d})({m[i]:.4g})" for _, i in zt[:8]) + (f" + {len(zt) - 8} smaller" if len(zt) > 8 else "")
                           + f" = {total:.3g}  (≈ 0)"]
    aH = m["H+"] * gam["H+"]
    W["pH"] = [f"a_H = {m['H+']:.4g} × {gam['H+']:.4f} = {aH:.4g}", f"pH = −log₁₀({aH:.4g}) = {-math.log10(aH):.4f}"]
    if "pH_free" in N:
        s, k = res["ph_scales"], 1 - c["frac"]
        W["pH_free"] = [f"pH_F = −log₁₀[{m['H+']:.4g} × {k:.4f}] = {s['Free']:.4f}"]
        W["pH_sws"] = [f"pH_SWS = −log₁₀[({m['H+']:.4g} + {m.get('HSO4-', 0):.4g} + {m.get('HF', 0):.4g}) × {k:.4f}] = {s['Seawater']:.4f}"]
    if "pH_total" in N:
        mHS = m.get("HSO4-", 0)
        W["pH_total"] = [f"pH_T = −log₁₀[({m['H+']:.4g} + {mHS:.4g}) × (1 − {c['frac']:.4f})] = {-math.log10((m['H+'] + mHS) * (1 - c['frac'])):.4f}"]

    if adds:
        W["cp"] = [f"c_p = 4.18 − 5.4 × {c['frac']:.4f} = {c['cp']:.4f} J/g/K"]
        W["heat"] = []
        for a in adds[-8:]:
            ds = f"{a['mol']:.4g} mol × ({a['dH']} kJ/mol)" if a["dH"] is not None else "0 (no heat of solution stored)"
            parts = [f"{k} {q:+.4g}" for k, n, q in a["rxn"]["parts"] if abs(q) > 0.0005]
            W["heat"].append(f"{a['formula']}: q = {ds} + ({a['rxn']['kJ']:.4g}) = {a['q_kJ']:.4g} kJ" + (f"; reactions: {', '.join(parts)} kJ" if parts else ""))
        W["temperature"] = [f"{a['formula']}: ΔT = −({a['q_kJ']:.4g} × 1000) / ({a['mass_g']:.1f} g × {a['cp']:.3f}) = {a['dT']:+.3f} K  →  {a['T_after']:.2f} °C"
                            for a in adds[res.get("heat_from", 0):][-8:]] + [f"Set to {c['T0']:.2f} °C → now {T:.2f} °C ({T - c['T0']:+.2f} K)"]
    for k, v in W.items():
        if k in N:
            N[k]["worked"] = v
    for n in N.values():
        n.setdefault("worked", [])


# ------------------------------------------------------------------------------------ renderers
CSS = """<style>
.eqt details{margin:2px 0 2px 0;border-left:2px solid rgba(128,128,128,.35);padding-left:10px}
.eqt summary{cursor:pointer;font-weight:600;padding:3px 0}
.eqt .tipwrap{display:inline-block;position:relative;margin-left:6px}
.eqt .tip{display:inline-block;width:17px;height:17px;line-height:17px;text-align:center;border-radius:50%;
  background:rgba(128,128,128,.25);font-size:11px;font-weight:700;cursor:help}
.eqt .tipbox{display:none;position:absolute;left:17px;top:-6px;width:340px;z-index:50;padding:8px 10px;border-radius:6px;
  background:#222;color:#fff;font-weight:400;font-size:13px;line-height:1.4;text-align:left;box-shadow:0 2px 8px rgba(0,0,0,.35)}
.eqt .tipwrap:hover .tipbox{display:block}
.eqt .tipbox a{color:#8ec5ff;text-decoration:underline}
.eqt .tipbox .wk{display:block;margin-top:5px;font-size:12px}
.eqt pre{margin:4px 0;padding:6px 10px;background:rgba(128,128,128,.12);border-radius:5px;white-space:pre-wrap;font-size:13px}
.eqt table{border-collapse:collapse;font-size:13px;margin:4px 0}
.eqt td{padding:1px 10px 1px 0;vertical-align:top}.eqt td:first-child{font-family:monospace;white-space:nowrap}
.eqt .val{font-size:13px;opacity:.85}.eqt .note{font-size:12px;opacity:.75;font-style:italic}
.eqt .ref{font-size:13px;opacity:.7;margin-left:10px}
</style>"""


def to_html(N, roots, open_all=False):
    e = html.escape

    def tip(n):
        links = "".join(f'<span class="wk">\U0001F4D6 <a href="{e(u, quote=True)}" target="_blank" rel="noopener noreferrer">'
                        f'Wikipedia: {e(lab)}</a></span>' for lab, u in n.get("wiki", []))
        return f'<span class="tipwrap"><span class="tip">i</span><span class="tipbox">{e(n["why"])}{links}</span></span>'
    shown = set()

    def node(i, depth):
        n = N[i]
        if i in shown:
            return f'<div class="ref" style="margin-left:{12*depth}px">↳ {e(n["name"])} (shown above)</div>'
        shown.add(i)
        body = "<pre>" + e("\n".join(n["eq"])).replace("\n", "<br>") + "</pre>"
        body += "<table>" + "".join(f"<tr><td>{e(s)}</td><td>{e(m)}</td><td>{e(u)}</td></tr>" for s, m, u in n["legend"]) + "</table>"
        if n.get("worked"):
            body += '<div class="val"><b>With your numbers:</b></div><pre>' + e("\n".join(n["worked"])).replace("\n", "<br>") + "</pre>"
        elif n["value"]:
            body += f'<div class="val"><b>This result:</b> {e(n["value"])}</div>'
        if n["note"]:
            body += f'<div class="note">{e(n["note"])}</div>'
        kids = "".join(node(c, depth + 1) for c in n["needs"])
        if n["needs"]:
            body += '<div class="note">Uses:</div>' + kids
        op = " open" if open_all else ""
        return (f'<details{op}><summary>{e(n["name"])}{tip(n)}</summary>{body}</details>')

    return CSS + '<div class="eqt">' + "".join(node(r, 0) for r in roots) + "</div>"


def to_text(N, roots):
    out, shown = [], set()

    def node(i, depth):
        n, pad = N[i], "    " * depth
        if i in shown:
            out.append(f"{pad}-> {n['name']} (shown above)")
            return
        shown.add(i)
        out.append(f"{pad}{n['name']}")
        out.append(f"{pad}  Purpose: {n['why']}")
        out.extend(f"{pad}  Wikipedia ({lab}): {u}" for lab, u in n.get("wiki", []))
        out.extend(f"{pad}  {l}" for l in n["eq"])
        out.append(f"{pad}  Where:")
        out.extend(f"{pad}    {s} = {m} [{u}]" for s, m, u in n["legend"])
        if n.get("worked"):
            out.append(f"{pad}  With your numbers:")
            out.extend(f"{pad}    {l}" for l in n["worked"])
        elif n["value"]:
            out.append(f"{pad}  This result: {n['value']}")
        if n["note"]:
            out.append(f"{pad}  Note: {n['note']}")
        out.append("")
        for c in n["needs"]:
            node(c, depth + 1)

    for r in roots:
        node(r, 0)
    return "\n".join(out)


def show_id(i):
    """Species name as shown in tables."""
    return {"H2BO3-": "B(OH)4-", "H3BO3": "B(OH)3", "H2CO3": "CO2*(aq)", "MgCO3": "MgCO3⁰(aq)", "CaCO3": "CaCO3⁰(aq)"}.get(i, i)


def report_text(res, beaker, refs_dict):
    from datetime import datetime
    N, roots = build_tree(res)
    L = ["EQUILIBRIUM BEAKER RESULTS", datetime.now().strftime("Generated %Y-%m-%d %H:%M"), "",
         "CONDITIONS", f"  Temperature: {res['T']:.2f} C (started at {res['T0']:.2f} C)", f"  Beaker: {'open to the air' if res['open_air'] else 'sealed'}", f"  Volume: {res['volume_mL']:.1f} mL (beaker {1500} mL)"]
    f = res.get("fill")
    if f:
        L.append(f"  Starting fill: {f['volume_mL']:g} mL, " + ("deionized water" if f["S"] == 0 else (f"natural seawater, S = {f['S']:g}, in equilibrium with air at {f['co2']['ppm']:g} ppm CO2" if f.get("co2") else f"artificial seawater (major salts only), S = {f['S']:g}")))
    L += ["", "ADDITIONS (in order)"] + [f"  {i+1}. {x}" for i, x in enumerate(beaker.log)]
    L += ["", "RESULTS", f"  pH (-log a_H): {res['pH']:.3f}"]
    if res.get("pH_total") is not None:
        L.append(f"  pH total scale: {res['pH_total']:.3f}")
    if (res.get("fill") or {}).get("S", 0) > 0:
        L.append(f"  pH seawater scale: {res['ph_scales']['Seawater']:.3f}")
        L.append(f"  pH free scale: {res['ph_scales']['Free']:.3f}")
    L += [f"  Conductivity: {res['kappa_mScm']:.4g} mS/cm", f"  Ionic strength: {res['I']:.4g} mol/kg water ({res['I_molar']:.4g} mol/L)",
          f"  Activity model: {res['model']}   Confidence: {res['confidence']} {res['conf_note']}", "",
          "SPECIES", f"  {'species':10s} {'charge':>6s} {'mol/L':>12s} {'mol/kg water':>14s} {'mg/L':>13s} {'gamma':>8s}"]
    for r in res["species"]:
        L.append(f"  {show_id(r['species']):10s} {r['charge']:6d} {r['mol/L']:12.4e} {r['mol/kg water']:14.4e} {r['mass conc. (mg/L)']:13.4e} {r['activity coeff.']:8.3f}")
    if res.get("saturation"):
        L += ["", "CALCIUM CARBONATE SATURATION (1 = in balance; no solid is modeled)", "  " + "   ".join(f"{k}: {v:.3g}" for k, v in res["saturation"]["omega"].items())]
    star = co2_star.parts(res)
    if star:
        L += ["", "COMPONENTS OF CO2*(aq) (already counted in the row above)"]
        L += [f"  {x['component']:28s} {x['mol/L']:12.4e} mol/L {x['mol/kg water']:12.4e} mol/kg water {x['mass conc. (mg/L)']:12.4e} mg/L" for x in star["rows"]]
    if res["warnings"]:
        L += ["", "WARNINGS"] + [f"  - {w}" for w in res["warnings"]]
    L += ["", "EQUATIONS (simplest first; indented equations feed the one above)", "", to_text(N, roots), "REFERENCES (sources used for this result)"]
    for k, what in res["uses"]:
        r = refs_dict[k]
        L.append(f"  [{k}] {r['cite']}" + (f" doi:{r['doi']}" if r["doi"] else ""))
        L.append("      Supplied: " + "; ".join(what))
    L += ["", "METHODS WRITTEN FOR THIS APP"] + [f"  {n}: {t}" for n, t in res["methods"]]
    return "\n".join(L)
