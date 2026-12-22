"""Beaker model: holds the contents, speciates, and reports pH, conductivity and species.

Activity models
  Pitzer  - only when the contents are limited to Na+, Cl-, H+, OH-, sulfate/bisulfate at 20-30 C
            (pitzer.solve_sulfate_system). Parameters are unverified, so it is labelled 'estimated'.
  Davies  - everything else. Concentrations are treated on the molal scale. Labelled by ionic strength.
Every result carries the equations used, the references involved, and warnings.
"""
import math
from scipy.optimize import brentq

from locker import Locker
from compounds import CompoundStore, WATER_M, species_mass
from pitzer import solve_sulfate_system, pK_vant_hoff, pKw
import pss78

R_GAS = 8.314462618
SW_SALT = "sulfuric acid (2nd step)"
CAPACITY_mL = 1500.0       # beaker size
FILL_LIMIT_mL = 1000.0     # largest starting fill; leaves headroom for additions and stirring

# Seawater at S = 35 (Waters & Millero reference composition), mol per kg of water
SW35 = {"Na+": 0.4861818, "Mg+2": 0.05474020, "Ca+2": 0.01075004, "K+": 0.01058004, "Cl-": 0.5692021}
SW35_SULFATE = 0.02927011

# Rough thermal constants (approximate, from memory)
H_NEUT_kJ = -55.8          # H+ + OH- -> H2O, kJ per mol
CP_WATER = 4.18            # J g-1 K-1
CP_SALT = 5.4              # cp = CP_WATER - CP_SALT * (mass fraction dissolved); about 3.99 for seawater


def cp_solution(frac):
    return max(2.5, CP_WATER - CP_SALT * frac)


def water_density(T):
    """Pure water density, kg/m3, UNESCO/Kell-type polynomial (UNESCO 1983), 0-40 C."""
    return (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2 + 1.001685e-4 * T**3
            - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)


def debye_A(T):
    return 0.4918 + 6.6097e-4 * (T - 25) + 5e-6 * (T - 25) ** 2


def davies_log_gamma(z, I, A):
    s = math.sqrt(I)
    return -A * z * z * (s / (1 + s) - 0.3 * I)


def r_conductivity(I):
    """Empirical ionic-strength correction to limiting conductivity, fitted to NaCl (approximate)."""
    s = math.sqrt(max(I, 0.0))
    return max(0.15, 1 - 0.6565 * s / (1 + 1.045 * s))


class Beaker:
    def __init__(self, locker=None, store=None, T_C=25.0):
        self.locker = locker or Locker("locker.json")
        self.store = store or CompoundStore(self.locker)
        self.T = T_C
        self.T0 = T_C
        self._anim_id = 0
        self.reset()

    # ------------------------------------------------------------ state
    def reset(self):
        self.water_g = 0.0
        self.dissolved_g = 0.0
        self.acids = {}        # acid-system name -> mol
        self.ions = {}         # ion id -> mol
        self.log = []          # human-readable history
        self.fill_info = None
        self.kappa_factor = 1.0
        self.adds = []         # one record per addition (heat, temperature change, worked-number strings)
        self.A_rem, self.B_rem = 0.0, 0.0     # unreacted acid / base equivalents, for the neutralisation heat
        self.last_add = None   # drives the pour animation
        self.recipe = []       # ordered operations, so a finished solution can be saved and replayed
        self.components = set()  # names of every compound that has gone into the beaker (for hazard notes)
        self.T = self.T0
        self._history = []

    def _snapshot(self):
        return (self.water_g, self.dissolved_g, dict(self.acids), dict(self.ions), list(self.log),
                self.fill_info, self.kappa_factor, self.T, self.T0, [dict(a) for a in self.adds], self.A_rem, self.B_rem,
                [dict(o) for o in self.recipe], set(self.components))

    def _restore(self, s):
        (self.water_g, self.dissolved_g, self.acids, self.ions, self.log, self.fill_info, self.kappa_factor,
         self.T, self.T0, self.adds, self.A_rem, self.B_rem, self.recipe, self.components) = s
        self.last_add = None

    def undo(self):
        if self._history:
            self._restore(self._history.pop())
            return True
        return False

    @property
    def has_additions(self):
        return bool(self.adds)

    def seawater_density(self, S):
        return water_density(self.T) + 0.75 * S

    def fill(self, kind, volume_mL=1000.0, salinity=0.0, T_C=None):
        """kind 'DI' or 'seawater-proportion'. Salinity 0-40 (practical, PSS-78)."""
        if volume_mL <= 0 or volume_mL > FILL_LIMIT_mL:
            raise ValueError(f"Starting volume must be between 0 and {FILL_LIMIT_mL:g} mL.")
        if not 0 <= salinity <= 40:
            raise ValueError("Salinity must be between 0 and 40.")
        self._history.append(self._snapshot())
        self.acids, self.ions = {}, {}
        if T_C is not None:
            self.T0 = float(T_C)                          # the fill temperature is the starting temperature
        self.T = self.T0
        self.adds, self.A_rem, self.B_rem, self.last_add = [], 0.0, 0.0, None
        self.recipe, self.components = [], set()
        S = 0.0 if kind == "DI" else float(salinity)
        rho = self.seawater_density(S)                    # kg/m3 == g/L
        mass_g = volume_mL * rho / 1000.0
        self.water_g = mass_g * (1 - S / 1000.0)
        self.dissolved_g = mass_g - self.water_g
        w_kg = self.water_g / 1000.0
        if S > 0:
            f = (S / 35.0) * 0.965 / (1 - S / 1000.0)
            for ion, m in SW35.items():
                self.ions[ion] = m * f * w_kg
            self.acids[SW_SALT] = SW35_SULFATE * f * w_kg
        self.fill_info = {"kind": kind, "S": S, "volume_mL": volume_mL}
        self.log = [f"Filled {volume_mL:g} mL {'deionized water' if S == 0 else f'seawater-proportion solution, S = {S:g}'}"]
        self.kappa_factor = 1.0
        if S > 0:
            kappa_pss = pss78.conductivity(S, self.T)
            model = self.result(_calibrating=True)["kappa_raw"]
            if model > 0:
                self.kappa_factor = kappa_pss / model
        self._history = self._history[-30:]
        return self

    def _apply(self, compound, mol, solute_g, water_g, label, kind, amount, calc_str):
        c = self.store.get(compound)
        self._history.append(self._snapshot())
        v_before, T_before = self.volume_mL(), self.T
        # --- heat: heat of solution of the product as supplied, plus neutralisation of acid and base equivalents
        a_eq, b_eq = c.get("acid_eq", 0.0) * mol, c.get("base_eq", 0.0) * mol
        ca, cb = min(self.A_rem, b_eq), min(self.B_rem, a_eq)       # new base meets old acid, new acid meets old base
        cancel = ca + cb
        self.A_rem += a_eq - cb - ca
        self.B_rem += b_eq - cb - ca
        dH = c.get("dH_soln_kJ")
        q_kJ = (dH * mol if dH is not None else 0.0) + H_NEUT_kJ * cancel
        for ac, n in c["acids"].items():
            self.acids[ac] = self.acids.get(ac, 0.0) + n * mol
        for i, n in c["ions"].items():
            self.ions[i] = self.ions.get(i, 0.0) + n * mol
        self.dissolved_g += solute_g
        self.water_g += water_g
        m_tot = self.water_g + self.dissolved_g
        cp = cp_solution(self.mass_fraction_dissolved())
        dT = -q_kJ * 1000.0 / (m_tot * cp)
        self.T += dT
        vol = self.volume_mL()
        self.adds.append({"compound": compound, "formula": c["formula"], "mol": mol, "calc": calc_str, "dH": dH,
                          "cancel": cancel, "q_kJ": q_kJ, "dT": dT, "T_after": self.T, "cp": cp, "mass_g": m_tot})
        self.log.append(label + f": {mol:.5g} mol; {self.T:.2f} \u00b0C ({dT:+.2f})")
        if dH is None:
            self.log[-1] += "  [no heat-of-solution value stored for this chemical; its own heat is not included]"
        if vol > CAPACITY_mL:
            self.log[-1] += f"  [volume now {vol:.0f} mL, beaker overflows]"
        self._anim_id += 1
        self.last_add = {"id": self._anim_id, "kind": kind, "amount": amount, "v_before": v_before, "v_after": vol,
                         "T_before": T_before, "T_after": self.T, "name": compound}

    def add(self, compound, mass_g):
        """Add a weighed amount (g of the product as supplied, i.e. including its assay)."""
        if self.water_g <= 0:
            raise ValueError("Fill the beaker first.")
        if mass_g <= 0:
            raise ValueError("Mass must be positive.")
        c = self.store.get(compound)
        M, M_anh, n_cw = self.store.masses(compound)
        mol = mass_g * c["assay"] / M
        solute = mol * M_anh          # anhydrous solute counts as dissolved; the rest of the weighed mass is water
        rho = c.get("density")
        kind, amount = ("liquid", mass_g / rho) if rho else ("solid", mass_g)
        self._apply(compound, mol, solute, mass_g - solute,
                    f"Added {mass_g:g} g {compound} ({c['formula']}, {c['assay']*100:g}% assay)", kind, amount,
                    f"n = {mass_g:g} g \u00d7 {c['assay']:g} / {M:.4g} g/mol = {mol:.4g} mol")
        self.recipe.append({"mode": "mass", "compound": compound, "amount": mass_g})
        self.components.add(compound)
        return mol

    def add_volume(self, compound, volume_mL, molarity=None):
        """Add a volume. molarity=None: the concentrated reagent as supplied (needs a density in the store).
        molarity=c: a stock solution of that compound's formula at c mol/L."""
        if self.water_g <= 0:
            raise ValueError("Fill the beaker first.")
        if volume_mL <= 0:
            raise ValueError("Volume must be positive.")
        c = self.store.get(compound)
        if molarity is None:
            rho = c.get("density")
            if not rho:
                raise ValueError(f"No density is stored for '{compound}'. Add it by mass, or give a stock-solution molarity.")
            mass_g = volume_mL * rho
            M, M_anh, n_cw = self.store.masses(compound)
            mol = mass_g * c["assay"] / M
            solute = mol * M_anh
            self._apply(compound, mol, solute, mass_g - solute,
                        f"Added {volume_mL:g} mL {compound} as supplied ({rho:g} g/mL, {c['formula']}, {c['assay']*100:g}% assay)",
                        "liquid", volume_mL,
                        f"n = {volume_mL:g} mL \u00d7 {rho:g} g/mL \u00d7 {c['assay']:g} / {M:.4g} g/mol = {mol:.4g} mol")
            self.recipe.append({"mode": "vol", "compound": compound, "amount": volume_mL, "molarity": None})
            self.components.add(compound)
            return mol
        if molarity <= 0:
            raise ValueError("Stock molarity must be positive.")
        M, M_anh, n_cw = self.store.masses(compound)
        mol = volume_mL / 1000.0 * molarity
        rho = (water_density(self.T) + 0.75 * M_anh * molarity) / 1000.0     # g/mL, rough
        mass_g = volume_mL * rho
        solute = mol * M_anh
        self._apply(compound, mol, solute, mass_g - solute,
                    f"Added {volume_mL:g} mL of {molarity:g} M {c['formula']} stock ({compound})", "liquid", volume_mL,
                    f"n = {molarity:g} mol/L \u00d7 {volume_mL/1000:g} L = {mol:.4g} mol")
        self.recipe.append({"mode": "vol", "compound": compound, "amount": volume_mL, "molarity": molarity})
        self.components.add(compound)
        return mol

    # ------------------------------------------------------------ saved solutions
    def composition(self):
        """Everything needed to use this beaker's contents as a reagent later (totals, not species)."""
        return {"acids": dict(self.acids), "ions": dict(self.ions), "water_g": self.water_g, "dissolved_g": self.dissolved_g,
                "volume_mL": self.volume_mL(), "A_rem": self.A_rem, "B_rem": self.B_rem, "T": self.T}

    def add_solution(self, sol, volume_mL):
        """Add volume_mL of a saved solution (a dict from SolutionStore). Its totals are scaled by volume and the
        speciation is re-solved here. The reagent is taken to be at the beaker's starting temperature; no heat of mixing
        is included, only neutralisation of any unreacted acid/base equivalents."""
        if self.water_g <= 0:
            raise ValueError("Fill the beaker first.")
        if volume_mL <= 0:
            raise ValueError("Volume must be positive.")
        comp = sol["composition"]
        f = volume_mL / comp["volume_mL"]
        self._history.append(self._snapshot())
        v_before, T_before = self.volume_mL(), self.T
        a_eq, b_eq = f * comp["A_rem"], f * comp["B_rem"]
        ca, cb = min(self.A_rem, b_eq), min(self.B_rem, a_eq)
        cancel = ca + cb
        self.A_rem += a_eq - cb - ca
        self.B_rem += b_eq - cb - ca
        q_kJ = H_NEUT_kJ * cancel
        for k, v in comp["acids"].items():
            self.acids[k] = self.acids.get(k, 0.0) + f * v
        for k, v in comp["ions"].items():
            self.ions[k] = self.ions.get(k, 0.0) + f * v
        self.water_g += f * comp["water_g"]
        self.dissolved_g += f * comp["dissolved_g"]
        m_tot = self.water_g + self.dissolved_g
        cp = cp_solution(self.mass_fraction_dissolved())
        dT = -q_kJ * 1000.0 / (m_tot * cp)
        self.T += dT
        vol = self.volume_mL()
        name = sol["name"]
        self.adds.append({"compound": f"saved solution: {name}", "formula": f"[{name}]", "mol": 0.0,
                          "calc": f"{volume_mL:g} mL of saved solution '{name}' = {f:.4g} x the saved volume ({comp['volume_mL']:.0f} mL); totals scaled by that factor",
                          "dH": 0.0, "cancel": cancel, "q_kJ": q_kJ, "dT": dT, "T_after": self.T, "cp": cp, "mass_g": m_tot})
        self.log.append(f"Added {volume_mL:g} mL of saved solution '{name}': {self.T:.2f} \u00b0C ({dT:+.2f}); no heat of mixing included")
        if vol > CAPACITY_mL:
            self.log[-1] += f"  [volume now {vol:.0f} mL, beaker overflows]"
        self.recipe.append({"mode": "solution", "name": name, "amount": volume_mL})
        self.components |= set(sol.get("components", []))
        self._anim_id += 1
        self.last_add = {"id": self._anim_id, "kind": "liquid", "amount": volume_mL, "v_before": v_before, "v_after": vol,
                         "T_before": T_before, "T_after": self.T, "name": name}

    def replay(self, sol, solutions):
        """Rebuild a saved recipe in a fresh beaker. solutions: the SolutionStore (a recipe may use other saved solutions)."""
        fi = sol["fill"]
        self.reset()
        self.fill(fi["kind"], fi["volume_mL"], fi["S"], T_C=sol["T0"])
        for op in sol["recipe"]:
            if op["mode"] == "mass":
                self.add(op["compound"], op["amount"])
            elif op["mode"] == "vol":
                self.add_volume(op["compound"], op["amount"], op.get("molarity"))
            else:
                self.add_solution(solutions.get(op["name"]), op["amount"])

    # ------------------------------------------------------------ derived
    def mass_fraction_dissolved(self):
        tot = self.water_g + self.dissolved_g
        return self.dissolved_g / tot if tot else 0.0

    def density(self):
        """kg/m3: pure water + 0.75 per g/kg dissolved. Rough; used only to convert mol/kg to mol/L."""
        return water_density(self.T) + 0.75 * 1000.0 * self.mass_fraction_dissolved()

    def volume_mL(self):
        tot = self.water_g + self.dissolved_g
        return tot / (self.density() / 1000.0) if tot else 0.0

    # ------------------------------------------------------------ chemistry
    def _pitzer_eligible(self):
        return 20 <= self.T <= 30 and self._pitzer_composition_ok()

    def _pitzer_composition_ok(self):
        if not any(v > 0 for v in list(self.ions.values()) + list(self.acids.values())):
            return False            # pure water: nothing for Pitzer to do
        if set(self.acids) - {SW_SALT}:
            return False
        if set(self.ions) - {"Na+", "Cl-"}:
            return False
        return True

    def _acid_systems(self):
        out = []
        for name, tot in self.acids.items():
            if tot <= 0:
                continue
            rec = self.locker.data["acids"][name]
            pKs = [pK_vant_hoff(s["pKa25"], s["dH_kJ"] if s.get("dH_kJ") is not None else 0.0, self.T + 273.15)
                   for s in rec["steps"]]
            out.append((name, tot, [m["id"] for m in rec["members"]], [m["charge"] for m in rec["members"]], pKs))
        return out

    def _polymers(self):
        return {n: (self.locker.data["acids"][n]["polymer_ref"], self.locker.data["acids"][n]["polymers"])
                for n, t in self.acids.items() if t > 0 and self.locker.data["acids"][n].get("polymers")}

    def _davies(self, w_kg):
        T = self.T
        A = debye_A(T)
        Kw = 10 ** -pKw(T + 273.15)
        systems = self._acid_systems()
        polys = self._polymers()
        fixed = {i: n / w_kg for i, n in self.ions.items() if n > 0}
        charges = {i: self.store.ion(i)["charge"] for i in fixed}

        def build(logh, gam):
            h = 10 ** logh
            aH = h * gam.get("H+", 1.0)
            sp = dict(fixed)
            for name, tot, ids, zs, pKs in systems:
                # ratios [k+1]/[k] = K_k * g_k / (a_H * g_k+1)
                rel = [1.0]
                for k, pK in enumerate(pKs):
                    rel.append(rel[-1] * 10 ** -pK * gam.get(ids[k], 1.0) / (aH * gam.get(ids[k + 1], 1.0)))
                den = sum(rel)
                T_kg = tot / w_kg
                x = T_kg                               # total of the monomer ladder (all protonation states)
                if name in polys:
                    ref, plist = polys[name]
                    fr = rel[ids.index(ref)] / den      # fraction of the ladder present as the reference monomer
                    for p in plist:
                        charges[p["id"]] = p["charge"]

                    def mono_poly(lx):
                        m_ref = 10 ** lx * fr
                        a_ref = m_ref * gam.get(ref, 1.0)
                        return {p["id"]: 10 ** p["logb"] * a_ref ** p["n"] * aH ** p["h"] / gam.get(p["id"], 1.0)
                                for p in plist}

                    def bal(lx):
                        pm = mono_poly(lx)
                        return 10 ** lx + sum(p["n"] * pm[p["id"]] for p in plist) - T_kg
                    lx = brentq(bal, -40, math.log10(T_kg) + 1e-9, xtol=1e-14)
                    x = 10 ** lx
                    for pid, v in mono_poly(lx).items():
                        sp[pid] = sp.get(pid, 0.0) + v
                for k, i in enumerate(ids):
                    sp[i] = sp.get(i, 0.0) + x * rel[k] / den
                    charges[i] = zs[k]
            sp["H+"], charges["H+"] = h, 1
            sp["OH-"], charges["OH-"] = Kw / (aH * gam.get("OH-", 1.0)), -1
            return sp

        def cb(logh, gam):
            sp = build(logh, gam)
            return sum(charges[i] * m for i, m in sp.items())

        gam = {}
        for it in range(200):
            f = lambda lh: cb(lh, gam)
            try:
                logh = brentq(f, -15, 1.5, xtol=1e-13)
            except ValueError:
                raise RuntimeError("Charge balance has no solution in the pH range -1.5 to 15.")
            sp = build(logh, gam)
            I = 0.5 * sum(m * charges[i] ** 2 for i, m in sp.items())
            new = {i: 10 ** davies_log_gamma(charges[i], I, A) if charges[i] else 1.0 for i in sp}
            if max(abs(math.log(new[i] / gam.get(i, 1.0))) for i in new) < 1e-10 and it > 0:
                gam = new
                break
            gam = {i: 0.5 * gam.get(i, 1.0) + 0.5 * new[i] for i in new}
        sp = build(logh, gam)
        I = 0.5 * sum(m * charges[i] ** 2 for i, m in sp.items())
        pH = -math.log10(sp["H+"] * gam["H+"])
        trace = [
            ("Ionic strength", "I = 1/2 sum(m_i z_i^2)  (molal scale)", f"I = {I:.5g} mol/kg"),
            ("Debye-Hueckel slope", "A(T) = 0.4918 + 6.6097e-4 (T-25) + 5e-6 (T-25)^2",
             f"A({T:g} C) = {A:.4f}"),
            ("Davies activity coefficient", "log10 g_i = -A z_i^2 [ sqrt(I)/(1+sqrt(I)) - 0.3 I ]; neutral species g = 1",
             ", ".join(f"g({i}) = {gam[i]:.3f}" for i in ("H+", "OH-") if i in gam)),
            ("Temperature dependence of pKa", "pK(T) = pK25 + dH/(R ln10) (1/T - 1/298.15)",
             "; ".join(f"{n}: " + ", ".join(f"{p:.3f}" for p in pk) for n, _, _, _, pk in systems) or "no weak acids present"),
            ("Mass action for each acid step", "a_H a_(k+1) / a_k = K_k  ->  m_(k+1)/m_k = K_k g_k / (a_H g_(k+1))",
             "speciation fractions from the products of these ratios"),
            ("Water autoionization", "a_H a_OH = Kw (a_w taken as 1)", f"pKw({T:g} C) = {pKw(T+273.15):.3f}"),
            ("Charge balance", "sum_i z_i m_i = 0, including m_H and m_OH", "solved for log10 m_H with Brent's method; activities iterated"),
            ("pH", "pH = -log10 a_H = -log10(m_H g_H)", f"pH = {pH:.3f}"),
        ]
        if polys:
            trace.insert(5, ("Polynuclear species", "m_species = beta a_ref^n a_H^h / g_species;  m_Mo,total = m_monomers + sum n_j m_j",
                             "; ".join(f"{p['id']}: log beta = {p['logb']:g}" for n_, (r_, pl_) in polys.items() for p in pl_)))
        sys_info = []
        for name, tot, ids, zs, pKs in systems:
            rec = self.locker.data["acids"][name]
            sys_info.append({"name": name, "total": tot / w_kg, "ids": ids, "zs": zs, "pK_T": pKs,
                             "pK25": [st["pKa25"] for st in rec["steps"]],
                             "dH": [st["dH_kJ"] if st.get("dH_kJ") is not None else 0.0 for st in rec["steps"]],
                             "polymers": rec.get("polymers", []), "polymer_ref": rec.get("polymer_ref")})
        return {"molality": sp, "gamma": gam, "charges": charges, "I": I, "pH": pH, "trace": trace,
                "model": "Davies", "A": A, "Kw": Kw, "systems": sys_info}

    def _pitzer(self, w_kg):
        S_tot = self.acids.get(SW_SALT, 0.0) / w_kg
        inp = {"H2SO4": S_tot, "NaOH": self.ions.get("Na+", 0.0) / w_kg, "HCl": self.ions.get("Cl-", 0.0) / w_kg}
        r = solve_sulfate_system(inp, self.T, self.locker)
        charges = {"H+": 1, "OH-": -1, "Na+": 1, "Cl-": -1, "HSO4-": -1, "SO4-2": -2}
        sp = {k: v for k, v in r["molality"].items()}
        return {"molality": sp, "gamma": r["gamma"], "charges": charges, "I": r["I"], "pH": r["pH_free"],
                "pH_total": r["pH_total"], "trace": r["trace"], "warnings": r["warnings"], "model": "Pitzer",
                "phi": r["phi"], "a_w": r["a_w"], "K": r["K_HSO4"], "Kw": 10 ** -pKw(self.T + 273.15)}

    # ------------------------------------------------------------ result
    def conductivity(self, conc, I):
        """mS/cm at T. conc: mol/L by ion id; lambda0 from the compound store."""
        k = 0.0
        for i, c in conc.items():
            ion = self.store.data["ions"].get(i)
            if ion and ion["lambda0"]:
                k += ion["lambda0"] * c
        return k * r_conductivity(I) * (1 + 0.02 * (self.T - 25.0))

    def result(self, _calibrating=False):
        if self.water_g <= 0:
            raise ValueError("The beaker is empty.")
        w_kg = self.water_g / 1000.0
        warnings, refs = [], ["Davies1962", "CRCHandbook", "UNESCO1983", "WaterKw", "ConductivityModel"]
        fallback = None
        res = None
        if self._pitzer_eligible():
            try:
                res = self._pitzer(w_kg)
                refs += ["Pitzer1991", "PitzerRoySilvester1977", "PitzerMayorga1973", "Humphreys2022"]
                warnings += res["warnings"]
                try:
                    fallback = self._davies(w_kg)
                except RuntimeError:
                    fallback = None
            except Exception as e:  # fall back, but say so
                warnings.append(f"Pitzer calculation failed ({e}); using Davies.")
                res = None
        if res is None:
            res = self._davies(w_kg)
            if self._pitzer_composition_ok() and not 20 <= self.T <= 30:
                warnings.append(f"The temperature is {self.T:.1f} \u00b0C, outside the 20\u201330 \u00b0C range where the Pitzer parameters "
                                "apply, so Davies is used for this solution.")
        I = res["I"]
        m = res["molality"]
        if self._polymers():
            refs += ["MoSpeciation"]
            warnings.append("Molybdate speciation uses formation constants from a data compilation (unverified), no temperature "
                            "dependence, and Davies activity coefficients, which are poor for highly charged polymolybdate ions "
                            "above I ~ 0.1. Treat polymer/monomer ratios as indicative only. Reduction and colour formation are not modelled.")
        dens = self.density()
        conc = {i: v * w_kg / (self.volume_mL() / 1000.0) for i, v in m.items() if v > 1e-12}
        kappa_raw = self.conductivity(conc, I)
        kappa = kappa_raw * self.kappa_factor

        if res["model"] == "Pitzer":
            conf = "estimated" if I <= 6 else "out of range"
            conf_note = "Pitzer parameters in the locker are unverified; H2SO4 gamma was about 10% low at 0.1 m in my earlier check."
        else:
            conf = "good" if I <= 0.1 else "estimated" if I <= 0.5 else "low" if I <= 2 else "unreliable"
            conf_note = f"Davies equation at I = {I:.3g} mol/kg."
            if I > 0.5:
                warnings.append("Davies is not reliable above about 0.5 mol/kg; seawater-strength results are rough.")
        if self.fill_info and self.fill_info["S"] > 0:
            warnings.append("Seawater fill has no carbonate or borate alkalinity, so its starting pH is that of the neutral "
                            "salt solution (about 7), not the real value near 8. Add NaHCO3 to represent alkalinity.")
            warnings.append("Seawater activity coefficients here are Davies only. My Pitzer seawater calculation did not "
                            "reproduce the published reference values and is not used.")
            refs += ["PSS78", "Hill1986", "WatersMillero2013"]
            warnings.append(f"Conductivity was scaled by {self.kappa_factor:.3f} to match PSS-78 for the starting fill; "
                            "that factor is applied to later additions too, which is only approximate.")
        for i in m:
            if i in self.store.data["ions"] and not self.store.ion(i)["verified"] and m[i] > 1e-6:
                warnings.append("Some ionic conductivities and acid constants are textbook values entered from memory and are unverified.")
                break
        vol = self.volume_mL()
        if vol > CAPACITY_mL:
            warnings.append(f"Volume is {vol:.0f} mL, over the {CAPACITY_mL:.0f} mL beaker: it would overflow.")
        elif vol > 0.8 * CAPACITY_mL:
            warnings.append(f"Beaker is over 80% full ({vol:.0f} of {CAPACITY_mL:.0f} mL); stirring may splash.")
        if any(self.locker.data["acids"][a].get("members") and a == "ammonium" for a in self.acids if self.acids[a] > 0):
            warnings.append("Ammonia is volatile; loss to air is not modelled.")

        rows = []
        for i, v in sorted(m.items(), key=lambda kv: -kv[1]):
            if v < 1e-12 and i not in ("H+", "OH-"):
                continue
            c_i = v * w_kg / (self.volume_mL() / 1000.0)
            try:
                dens_i = c_i * species_mass(i)
            except Exception:
                dens_i = float("nan")
            rows.append({"species": i, "charge": res["charges"].get(i, 0), "mol/L": c_i, "mol/kg water": v,
                         "density (g/mL)": dens_i / 1000.0, "activity coeff.": res["gamma"].get(i, 1.0)})
        out = {"pH": res["pH"], "pH_total": res.get("pH_total") if self.acids.get(SW_SALT, 0) > 0 else None, "I": I, "kappa_mScm": kappa, "kappa_raw": kappa_raw,
               "volume_mL": vol, "density": dens, "model": res["model"], "confidence": conf, "conf_note": conf_note,
               "species": rows, "warnings": list(dict.fromkeys(warnings)), "trace": list(res["trace"]),
               "refs": list(dict.fromkeys(refs)), "T": self.T,
               "totals": {k: v / w_kg for k, v in {**self.ions, **self.acids}.items() if v > 0},
               "has_sulfate": self.acids.get(SW_SALT, 0) > 0, "water_kg": w_kg, "kappa_factor": self.kappa_factor, "fill": self.fill_info}
        out["trace"].append(("Conductivity", "kappa = sum_i lambda0_i c_i * r(I) * [1 + 0.02 (T-25)];  r = 1 - 0.6565 sqrt(I)/(1 + 1.045 sqrt(I))",
                             f"kappa = {kappa:.4g} mS/cm" + (f" (after PSS-78 calibration x {self.kappa_factor:.3f})" if self.kappa_factor != 1 else "")))
        out["trace"].append(("Volume", "rho = rho_water(T) + 0.75 (g dissolved / kg solution);  V = mass / rho",
                             f"rho = {dens:.1f} kg/m3, V = {vol:.1f} mL"))
        if fallback:
            out["davies_compare"] = {"pH": fallback["pH"], "I": fallback["I"]}
        terms = [(i, self.store.ion(i)["lambda0"], conc[i]) for i in conc
                 if i in self.store.data["ions"] and self.store.ion(i)["lambda0"]]
        r_I = r_conductivity(I)
        tfac = 1 + 0.02 * (self.T - 25.0)
        out["density_g_mL"] = dens / 1000.0
        out["T0"] = self.T0
        out["dT_total"] = self.T - self.T0
        out["adds"] = [dict(a) for a in self.adds]
        out["heat_missing"] = [a["compound"] for a in self.adds if a["dH"] is None]
        if out["heat_missing"]:
            out["warnings"].append("No heat-of-solution value is stored for: " + ", ".join(dict.fromkeys(out["heat_missing"])) +
                                   ". Their own heat is not included, so the temperature change is underestimated.")
        if self.adds:
            out["refs"].append("ThermalModel")
            out["warnings"].append("Temperature is an approximate adiabatic estimate (heats of solution into water plus "
                                   "neutralisation, no heat loss, no concentration dependence).")
        out["calc"] = {"T": self.T, "T_K": self.T + 273.15, "T0": self.T0, "w_kg": w_kg, "V_mL": vol, "rho": dens / 1000.0,
                       "rho_w": water_density(self.T) / 1000.0, "water_g": self.water_g, "dissolved_g": self.dissolved_g,
                       "frac": self.mass_fraction_dissolved(), "cp": cp_solution(self.mass_fraction_dissolved()),
                       "A": res.get("A"), "Kw": res.get("Kw"), "systems": res.get("systems") or [],
                       "phi": res.get("phi"), "a_w": res.get("a_w"), "K": res.get("K"),
                       "kappa_terms": terms, "kappa0": sum(l * c for _, l, c in terms), "r_I": r_I, "tfac": tfac,
                       "kf": self.kappa_factor, "kappa": kappa, "molality": dict(m), "charges": dict(res["charges"]),
                       "gamma": dict(res["gamma"]), "I": I, "pH": res["pH"], "conc": conc}
        if res["model"] == "Pitzer":
            from locker import _key
            zc = res["charges"]
            cats = [i for i in m if zc.get(i, 0) > 0 and m[i] > 1e-9]
            ans = [i for i in m if zc.get(i, 0) < 0 and m[i] > 1e-9]
            D = self.locker.data
            pz = {"binary": [], "theta": [], "psi": []}
            for ci in cats:
                for ai in ans:
                    rec = self.locker.binary(ci, ai)
                    if rec:
                        pz["binary"].append((ci, ai, rec["beta0"], rec["beta1"], rec["beta2"], rec["Cphi"]))
            for grp in (cats, ans):
                for x in range(len(grp)):
                    for y in range(x + 1, len(grp)):
                        rec = D["theta"].get(_key(grp[x], grp[y]))
                        if rec:
                            pz["theta"].append((grp[x], grp[y], rec["theta"]))
            for grp, other in ((cats, ans), (ans, cats)):
                for x in range(len(grp)):
                    for y in range(x + 1, len(grp)):
                        for o in other:
                            rec = D["psi"].get(_key(grp[x], grp[y], o))
                            if rec:
                                pz["psi"].append((grp[x], grp[y], o, rec["psi"]))
            out["calc"]["pitz"] = pz
        return out


if __name__ == "__main__":
    b = Beaker(Locker("locker.json"))
    def show(label, r, ref=""):
        print(f"{label:38s} pH {r['pH']:7.3f}  kappa {r['kappa_mScm']:8.3f} mS/cm  I {r['I']:.4g}  {r['model']}/{r['confidence']}  {ref}")
    b.fill("DI", 1000); show("DI water", b.result(), "(expect 7.00, ~0.001)")
    b.fill("DI", 1000); b.add("hydrochloric acid (37 wt%)", 8.2); show("~0.1 M HCl", b.result(), "(expect ~1.1, ~39)")
    b.fill("DI", 1000); b.add("sodium hydroxide", 4.0); show("0.1 M NaOH", b.result(), "(expect ~13, ~22)")
    b.fill("DI", 1000); b.add("acetic acid (glacial)", 6.005); show("0.1 M acetic acid", b.result(), "(expect 2.88, ~0.5)")
    b.fill("DI", 1000); b.add("sodium chloride", 5.844); show("0.1 mol NaCl", b.result(), "(expect ~10.7 mS/cm)")
    b.fill("DI", 1000); b.add("sulfuric acid (98 wt%)", 10.0); show("~0.1 M H2SO4", b.result())
    for S in (0.5, 10, 35, 40):
        b.fill("seawater", 1000, S); r = b.result(); show(f"seawater S={S}", r, f"pss78 {pss78.conductivity(S,25):.3f}")
    b.fill("seawater", 1000, 35); print("raw model kappa at S=35:", b.result()["kappa_raw"])
    b.fill("DI", 1000); b.add("sodium bicarbonate", 0.2); show("2.4 mM NaHCO3", b.result())
