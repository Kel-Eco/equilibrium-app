"""Beaker model: holds the contents, speciates, and reports pH, conductivity and species.

Activity models (activity.py), one for the whole solution, chosen afresh for every result from what is in the beaker
  Davies  - ionic strength below DILUTE_I
  Pitzer  - when published constants cover at least COVER of the cation-anion interactions
  SIT     - otherwise
The visitor can also fix the model (Beaker.model_choice).
Every result carries the equations used, the references involved, and messages (messages.py) that apply to the mixture.
"""
import math
from scipy.optimize import brentq

from locker import Locker
from compounds import CompoundStore, WATER_M, species_mass
from pitzer import pK_vant_hoff, pKw
import activity
import heat
from activity import debye_A
import pss78
import copy

import air_co2
import ph_scales
import saturation

R_GAS = 8.314462618
SW_SALT = "sulfuric acid (2nd step)"
CAPACITY_mL = 1500.0       # beaker size
DILUTE_I = 0.1             # mol/kg: Davies below this
COVER = 0.97               # share of interactions that need Pitzer constants before Pitzer is chosen
FILL_LIMIT_mL = 1000.0     # largest starting fill; leaves headroom for additions and stirring

# Seawater at S = 35 (Waters & Millero reference composition), mol per kg of water
SW35 = {"Na+": 0.4861818, "Mg+2": 0.05474020, "Ca+2": 0.01075004, "K+": 0.01058004, "Cl-": 0.5692021}
SW35_SULFATE = 0.02927011
# Natural seawater at S = 35: Reference Composition totals (Millero et al. 2008), mol per kg of water. Carbon is set by the air.
NAT35 = {"Na+": 0.4860597, "Mg+2": 0.0547421, "Ca+2": 0.0106568, "K+": 0.0105797, "Sr+2": 0.0000940, "Cl-": 0.5657647, "Br-": 0.0008728}
NAT35_ACIDS = {"sulfuric acid (2nd step)": 0.0292643, "boric acid": 0.0004303, "hydrofluoric acid": 0.0000708}

# Rough thermal constants (approximate, from memory)
CP_WATER = 4.18            # J g-1 K-1
CP_SALT = 5.4              # cp = CP_WATER - CP_SALT * (mass fraction dissolved); about 3.99 for seawater


def cp_solution(frac):
    return max(2.5, CP_WATER - CP_SALT * frac)


def water_density(T):
    """Pure water density, kg/m3, UNESCO/Kell-type polynomial (UNESCO 1983), 0-40 C."""
    return (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2 + 1.001685e-4 * T**3
            - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)


def log_K_pair(metal, T):
    """log10 K for metal + CO3(2-) = metal-CO3 (aq). Mg: Plummer et al. 1988; Ca: Plummer and Busenberg 1982."""
    TK = T + 273.15
    if metal == "Mg+2":
        return -32.225 + 1093.486 / TK + 12.72433 * math.log10(TK)
    return -1228.732 - 0.299444 * TK + 35512.75 / TK + 485.818 * math.log10(TK)


CARB = "carbonic acid"
ION_PAIR = {"Mg+2": "MgCO3", "Ca+2": "CaCO3"}


def r_conductivity(I):
    """Empirical ionic-strength correction to limiting conductivity, fitted to NaCl (approximate)."""
    s = math.sqrt(max(I, 0.0))
    return max(0.15, 1 - 0.6565 * s / (1 + 1.045 * s))


class Beaker:
    def __init__(self, locker=None, store=None, T_C=25.0):
        self.model_choice = "auto"          # or "Davies", "SIT", "Pitzer"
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
        self.last_add = None   # drives the pour animation
        self.recipe = []       # ordered operations, so a finished solution can be saved and replayed
        self.components = set()  # names of every compound that has gone into the beaker (for hazard notes)
        self.T = self.T_ref = self.T0     # T_ref: the temperature last set by hand; heat of mixing counts from there
        self.heat_from = 0     # index of the first addition since then
        self.open_air, self.air_ppm, self.air = False, air_co2.AIR_PPM, None     # air: the last CO2 equilibrium with the air
        self._omega_cache = {}   # seawater scaling of the saturation state, by model and temperature
        self._fill_state = None  # starting seawater, for the conductivity calibration
        self.last_change = None  # result before the last temperature or lid change
        self._history = []

    def _snapshot(self):
        return (self.water_g, self.dissolved_g, dict(self.acids), dict(self.ions), list(self.log),
                self.fill_info, self.kappa_factor, self.T, self.T0, [dict(a) for a in self.adds],
                [dict(o) for o in self.recipe], set(self.components), self.T_ref, self.heat_from, self.open_air, self.air_ppm, self.air, self._fill_state)

    def _restore(self, s):
        (self.water_g, self.dissolved_g, self.acids, self.ions, self.log, self.fill_info, self.kappa_factor,
         self.T, self.T0, self.adds, self.recipe, self.components,
         self.T_ref, self.heat_from, self.open_air, self.air_ppm, self.air, self._fill_state) = s
        self.last_add = self.last_change = None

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

    def fill(self, kind, volume_mL=1000.0, salinity=0.0, T_C=None, co2_ppm=None):
        """kind 'DI', 'seawater' (artificial, six major ions) or 'natural' (eleven ions, carbon set by air at co2_ppm).
        Salinity 0-40 (practical, PSS-78)."""
        if volume_mL <= 0 or volume_mL > FILL_LIMIT_mL:
            raise ValueError(f"Starting volume must be between 0 and {FILL_LIMIT_mL:g} mL.")
        if not 0 <= salinity <= 40:
            raise ValueError("Salinity must be between 0 and 40.")
        self._history.append(self._snapshot())
        self.acids, self.ions = {}, {}
        if T_C is not None:
            self.T0 = float(T_C)                          # the fill temperature is the starting temperature
        self.T = self.T_ref = self.T0
        self.adds, self.last_add = [], None
        self.heat_from, self.open_air, self.air, self._fill_state, self.last_change = 0, False, None, None, None
        if co2_ppm is not None and not 1 <= float(co2_ppm) <= 100000:
            raise ValueError("CO2 in the air must be between 1 and 100,000 ppm.")
        self.air_ppm = air_co2.AIR_PPM if co2_ppm is None else float(co2_ppm)
        self.recipe, self.components = [], set()
        S = 0.0 if kind == "DI" else float(salinity)
        rho = self.seawater_density(S)                    # kg/m3 == g/L
        mass_g = volume_mL * rho / 1000.0
        self.water_g = mass_g * (1 - S / 1000.0)
        self.dissolved_g = mass_g - self.water_g
        w_kg = self.water_g / 1000.0
        if S > 0:
            f = (S / 35.0) * 0.965 / (1 - S / 1000.0)
            natural = kind == "natural"
            for ion, m in (NAT35 if natural else SW35).items():
                self.ions[ion] = m * f * w_kg
            for name, m in (NAT35_ACIDS if natural else {SW_SALT: SW35_SULFATE}).items():
                self.acids[name] = m * f * w_kg
        self.fill_info = {"kind": kind, "S": S, "volume_mL": volume_mL}
        if S > 0 and kind == "natural":
            ch = lambda i: self.store.ion(i)["charge"]
            alk = (sum(n * ch(i) for i, n in self.ions.items()) - 2 * self.acids[SW_SALT] - self.acids["hydrofluoric acid"]) / w_kg
            self._to_air(count_mass=False)             # its mass is already part of the salinity
            self.air["alk"] = alk
            self.fill_info["co2"] = dict(self.air)
        self.log = [f"Filled {volume_mL:g} mL {'deionized water' if S == 0 else f'natural seawater, S = {S:g}, in equilibrium with air at {self.air_ppm:g} ppm CO2' if kind == 'natural' else f'artificial seawater (major salts only), S = {S:g}'}"]
        self.kappa_factor = 1.0
        if S > 0:
            self._omega_cache = {}
            self._fill_state = (self.water_g, self.dissolved_g, dict(self.acids), dict(self.ions))
            self.kappa_factor = self._calibration(self.T)
        self._anim_id += 1
        self.last_add = {"id": self._anim_id, "kind": "fill", "amount": volume_mL, "v_before": 0.0, "v_after": self.volume_mL(),
                         "T_before": self.T, "T_after": self.T, "name": "fill"}
        self._history = self._history[-30:]
        return self

    # ------------------------------------------------------------ air and temperature
    def _to_air(self, count_mass=True, guess=None):
        """Set total carbon so that dissolved CO2 matches the air. Every other total is unchanged, so alkalinity is too.
        guess: total carbon at a nearby temperature, for a quicker and slightly looser solution."""
        w_kg = self.water_g / 1000.0
        S = self.fill_info["S"] or min(40.0, 1000.0 * self.mass_fraction_dissolved())
        c = air_co2.dissolved(self.air_ppm, self.T, S)
        old = self.acids.get(CARB, 0.0)

        def miss(total):
            self.acids[CARB] = total * w_kg
            return self._pick(w_kg)[0]["molality"]["H2CO3"] / c["m"] - 1

        lo, hi = 0.5 * c["m"], max(3 * c["m"], 1.3 * old / w_kg)
        try:
            if guess:                                   # secant steps on log scales; falls through to the bracketed search if they stall
                x0, x1 = math.log(guess), math.log(guess) - 0.01
                f0, f1 = (math.log(miss(math.exp(x)) + 1) for x in (x0, x1))
                for _ in range(6):
                    if abs(f1) < 1e-4:
                        lo = hi = math.exp(x1)
                        break
                    x0, f0, x1 = x1, f1, x1 - max(-0.5, min(0.5, f1 * (x1 - x0) / (f1 - f0)))
                    f1 = math.log(miss(math.exp(x1)) + 1)
            while lo < hi and miss(hi) < 0:
                lo, hi = hi, 2 * hi
                if hi > 15:
                    raise ValueError
            total = brentq(miss, lo, hi, xtol=1e-13, rtol=1e-9) if lo < hi else lo
        except (ValueError, RuntimeError, ZeroDivisionError):
            self.acids[CARB] = old
            raise ValueError("This mixture has no solution in equilibrium with the air that the app can find. Keep the beaker sealed.") from None
        self.acids[CARB] = total * w_kg
        if count_mass:
            self.dissolved_g = max(0.0, self.dissolved_g + (total * w_kg - old) * 44.01)
        self.air = {**c, "alk": None, "total": total, "moved_mmol": (total * w_kg - old) * 1000}

    def _breathe(self):
        """After any change: exchange CO2 if the beaker is open; put everything back if that fails."""
        if self.open_air:
            try:
                self._to_air()
            except ValueError:
                self._restore(self._history.pop())
                raise

    def _calibration(self, T):
        """Factor that makes the model match PSS-78 for the starting seawater at T."""
        if not self._fill_state:
            return 1.0
        c = copy.copy(self)
        (c.water_g, c.dissolved_g, c.acids, c.ions), c.T, c.adds = self._fill_state, T, []
        model = c.result(_calibrating=True)["kappa_raw"]
        return pss78.conductivity(self.fill_info["S"], T) / model if model > 0 else 1.0

    def _saturation(self, res):
        """Calcite and aragonite saturation states, or None without both calcium and carbonate."""
        iap = saturation.product(res)
        if iap <= 0:
            return None
        S, T, scale = self.fill_info["S"], round(min(40.0, max(5.0, self.T)), 2), None
        if self._fill_state and S >= 5:
            key = (res["model"], T, S)
            if key not in self._omega_cache:
                c = copy.copy(self)
                c.water_g, c.dissolved_g, c.acids, c.ions = self._fill_state
                c.T, c.acids = T, {CARB: 1e-7, **c.acids}      # a trace, in case the starting seawater held no carbonate
                try:
                    self._omega_cache[key] = saturation.seawater_factor(c._solve(c.water_g / 1000.0, res["model"]), T, S)
                except RuntimeError:
                    self._omega_cache[key] = None
            scale = self._omega_cache[key]
        logK = {k: saturation.log_K(k, self.T) for k in saturation.MINERALS}
        return {"iap": iap, "log_K": logK, "factor": scale, "omega": {k: iap / 10 ** logK[k] * (scale[k] if scale else 1.0) for k in logK}}

    def _change(self, kind, label, T_before):
        self._anim_id += 1
        v = self.volume_mL()
        self.last_add = {"id": self._anim_id, "kind": kind, "amount": 0, "v_before": v, "v_after": v, "T_before": T_before, "T_after": self.T, "name": label}

    def set_temperature(self, T_C):
        """Heat or cool the beaker on the plate."""
        if self.water_g <= 0:
            raise ValueError("Fill the beaker first.")
        if not 0 <= T_C <= 100:
            raise ValueError("Temperature must be between 0 and 100 \u00b0C.")
        before, T_before = self.result(), self.T
        self._history.append(self._snapshot())
        self.T = self.T_ref = float(T_C)
        self.heat_from = len(self.adds)
        self._breathe()
        self.kappa_factor = self._calibration(self.T)
        self.recipe.append({"mode": "temp", "T": self.T})
        self.log.append(f"{'Heated' if self.T > T_before else 'Cooled'} from {T_before:.2f} to {self.T:.2f} \u00b0C" + self._air_note())
        self._change("temp", "temperature", T_before)
        self.last_change = {"res": before, "label": f"from {T_before:.1f} \u00b0C"}

    def set_air(self, open_air, ppm=None):
        """Take the lid off (CO2 then matches the air after every change) or put it back on."""
        if self.water_g <= 0:
            raise ValueError("Fill the beaker first.")
        ppm = self.air_ppm if ppm is None else float(ppm)
        if not 1 <= ppm <= 100000:
            raise ValueError("CO2 in the air must be between 1 and 100,000 ppm.")
        if open_air == self.open_air and ppm == self.air_ppm:
            return
        before, was_open = self.result(), self.open_air
        self._history.append(self._snapshot())
        self.open_air, self.air_ppm = bool(open_air), ppm
        self._breathe()
        self.recipe.append({"mode": "air", "open": self.open_air, "ppm": ppm})
        self.log.append("Opened to the air" + self._air_note() if self.open_air else "Sealed with a lid")
        self._change("lid_off" if self.open_air and not was_open else ("lid_on" if was_open and not self.open_air else "air"), "lid", self.T)
        self.last_change = {"res": before, "label": "from before opening" if not was_open else "from the previous air"} if self.open_air else None

    def _air_note(self):
        return f"; matched to air at {self.air_ppm:g} ppm CO2 ({self.air['moved_mmol']:+.3g} mmol CO2)" if self.open_air else ""

    def curve(self, temps, open_air):
        """Results for the present contents at each temperature, sealed or open. Temperatures that cannot be solved are skipped."""
        out, guess = [], None
        for T in temps:
            c = copy.copy(self)
            c.acids, c.ions, c.open_air, c.T, c.T_ref = dict(self.acids), dict(self.ions), open_air, float(T), float(T)
            try:
                if open_air:
                    c._to_air(guess=guess)
                    guess = c.air["total"]
                c.kappa_factor = self._calibration(float(T))
                out.append((float(T), c.result()))
            except (ValueError, RuntimeError):
                pass
        return out

    def preview(self, fn):
        """The temperature after fn(beaker), without changing this beaker."""
        trial = copy.deepcopy(self, {id(self.locker): self.locker, id(self.store): self.store})
        fn(trial)
        return trial.T

    def _side(self, comp=None, factor=1.0):
        """Species amounts at the present temperature, for the heat balance. comp: a saved solution's composition. None if it cannot be solved."""
        c = self
        if comp:
            c = copy.copy(self)
            c.acids, c.ions, c.water_g, c.dissolved_g = dict(comp["acids"]), dict(comp["ions"]), comp["water_g"], comp["dissolved_g"]
        w = c.water_g / 1000.0
        try:
            return heat.Side(c._pick(w)[0], w, factor)
        except RuntimeError:
            return None

    def _reaction_heat(self, old, brought=None, reagent=None):
        """{'kJ', 'parts', 'unknown', 'ok'} for the reactions after an addition, at the temperature before it and before any CO2 exchange."""
        new = self._side()
        if old is None or new is None or (brought is None and reagent is None):
            return {"kJ": 0.0, "parts": [], "unknown": [], "ok": False}
        kJ, parts, unknown = heat.reactions(old, new, brought, reagent)
        return {"kJ": kJ, "parts": parts, "unknown": unknown, "ok": True}

    def _apply(self, compound, mol, solute_g, water_g, label, kind, amount, calc_str):
        c = self.store.get(compound)
        self._history.append(self._snapshot())
        v_before, T_before = self.volume_mL(), self.T
        brought = {"acids": {k: n * mol for k, n in c["acids"].items()}, "ions": {k: n * mol for k, n in c["ions"].items()},
                   "water_g": water_g, "solute_g": solute_g}
        old = self._side()
        dH = c.get("dH_soln_kJ")
        for ac, n in c["acids"].items():
            self.acids[ac] = self.acids.get(ac, 0.0) + n * mol
        for i, n in c["ions"].items():
            self.ions[i] = self.ions.get(i, 0.0) + n * mol
        self.dissolved_g += solute_g
        self.water_g += water_g
        # heat: dissolving the product as supplied, plus every reaction that follows (from the species before and after)
        rxn = self._reaction_heat(old, brought=brought)
        q_kJ = (dH * mol if dH is not None else 0.0) + rxn["kJ"]
        m_tot = self.water_g + self.dissolved_g
        cp = cp_solution(self.mass_fraction_dissolved())
        dT = -q_kJ * 1000.0 / (m_tot * cp)
        self.T += dT
        self._breathe()
        self.last_change = None
        vol = self.volume_mL()
        self.adds.append({"compound": compound, "formula": c["formula"], "mol": mol, "calc": calc_str, "dH": dH,
                          "rxn": rxn, "q_kJ": q_kJ, "dT": dT, "T_after": self.T, "cp": cp, "mass_g": m_tot})
        self.log.append(label + f": {mol:.5g} mol; {self.T:.2f} \u00b0C ({dT:+.2f})" + self._air_note())
        if dH is None:
            self.log[-1] += "  [no heat-of-solution value stored for this chemical; its own heat is not included]"
        if vol > CAPACITY_mL:
            self.log[-1] += f"  [volume now {vol:.0f} mL, beaker overflows]"
        self._anim_id += 1
        self.last_add = {"id": self._anim_id, "kind": kind, "amount": amount, "v_before": v_before, "v_after": vol,
                         "T_before": T_before, "T_after": self.T, "name": compound,
                         "brought": brought}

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
                "volume_mL": self.volume_mL(), "T": self.T}

    def add_solution(self, sol, volume_mL):
        """Add volume_mL of a saved solution (a dict from SolutionStore). Its totals are scaled by volume and the
        speciation is re-solved here. The reagent is taken to be at the beaker's starting temperature; no heat of mixing
        is included, only the heat of the reactions between the two solutions."""
        if self.water_g <= 0:
            raise ValueError("Fill the beaker first.")
        if volume_mL <= 0:
            raise ValueError("Volume must be positive.")
        comp = sol["composition"]
        f = volume_mL / comp["volume_mL"]
        self._history.append(self._snapshot())
        v_before, T_before = self.volume_mL(), self.T
        old = self._side()
        reagent = self._side(comp, f)
        for k, v in comp["acids"].items():
            self.acids[k] = self.acids.get(k, 0.0) + f * v
        for k, v in comp["ions"].items():
            self.ions[k] = self.ions.get(k, 0.0) + f * v
        self.water_g += f * comp["water_g"]
        self.dissolved_g += f * comp["dissolved_g"]
        rxn = self._reaction_heat(old, reagent=reagent)
        q_kJ = rxn["kJ"]
        m_tot = self.water_g + self.dissolved_g
        cp = cp_solution(self.mass_fraction_dissolved())
        dT = -q_kJ * 1000.0 / (m_tot * cp)
        self.T += dT
        self._breathe()
        self.last_change = None
        vol = self.volume_mL()
        name = sol["name"]
        self.adds.append({"compound": f"saved solution: {name}", "formula": f"[{name}]", "mol": 0.0,
                          "calc": f"{volume_mL:g} mL of saved solution '{name}' = {f:.4g} x the saved volume ({comp['volume_mL']:.0f} mL); totals scaled by that factor",
                          "dH": 0.0, "rxn": rxn, "q_kJ": q_kJ, "dT": dT, "T_after": self.T, "cp": cp, "mass_g": m_tot})
        self.log.append(f"Added {volume_mL:g} mL of saved solution '{name}': {self.T:.2f} \u00b0C ({dT:+.2f}); no heat of mixing included" + self._air_note())
        if vol > CAPACITY_mL:
            self.log[-1] += f"  [volume now {vol:.0f} mL, beaker overflows]"
        self.recipe.append({"mode": "solution", "name": name, "amount": volume_mL})
        self.components |= set(sol.get("components", []))
        self._anim_id += 1
        self.last_add = {"id": self._anim_id, "kind": "liquid", "amount": volume_mL, "v_before": v_before, "v_after": vol,
                         "T_before": T_before, "T_after": self.T, "name": name, "solution": True,
                         "brought": {"acids": {k: f * v for k, v in comp["acids"].items()}, "ions": {k: f * v for k, v in comp["ions"].items()},
                                     "water_g": f * comp["water_g"], "solute_g": f * comp["dissolved_g"]}}

    def replay(self, sol, solutions):
        """Rebuild a saved recipe in a fresh beaker. solutions: the SolutionStore (a recipe may use other saved solutions)."""
        fi = sol["fill"]
        self.reset()
        self.fill(fi["kind"], fi["volume_mL"], fi["S"], T_C=sol["T0"], co2_ppm=(fi.get("co2") or {}).get("ppm"))
        for op in sol["recipe"]:
            if op["mode"] == "mass":
                self.add(op["compound"], op["amount"])
            elif op["mode"] == "vol":
                self.add_volume(op["compound"], op["amount"], op.get("molarity"))
            elif op["mode"] == "temp":
                self.set_temperature(float(op["T"]))
            elif op["mode"] == "air":
                self.set_air(bool(op["open"]), op.get("ppm"))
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

    def _solve(self, w_kg, model):
        """Speciate with one activity model."""
        T = self.T
        A = debye_A(T)
        gfun, extra, aw = activity.MODELS[model], self._own_pitzer(), 1.0
        Kw = 10 ** -pKw(T + 273.15)
        systems = self._acid_systems()
        polys = self._polymers()
        fixed = {i: n / w_kg for i, n in self.ions.items() if n > 0}
        charges = {i: self.store.ion(i)["charge"] for i in fixed}
        # neutral MgCO3 and CaCO3 ion pairs
        metals = {i: 10 ** log_K_pair(i, T) for i in ION_PAIR if fixed.get(i, 0) > 0 and self.acids.get(CARB, 0) > 0}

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
                if name == CARB and metals:
                    # free CO3 = c:  c * den/rel + sum K' M c / (1 + K' c) = total carbonate, with M the total metal
                    Kp = {i: K * gam.get(i, 1.0) * gam.get("CO3-2", 1.0) / gam.get(ION_PAIR[i], 1.0) for i, K in metals.items()}
                    q = den / rel[-1]
                    c = brentq(lambda v: v * q + sum(k * fixed[i] * v / (1 + k * v) for i, k in Kp.items()) - T_kg, 0.0, 1.000001 * T_kg / q, xtol=1e-300, rtol=1e-14)
                    for i, k in Kp.items():
                        sp[i] = fixed[i] / (1 + k * c)
                        sp[ION_PAIR[i]], charges[ION_PAIR[i]] = fixed[i] - sp[i], 0
                    x = c * q
                for k, i in enumerate(ids):
                    sp[i] = sp.get(i, 0.0) + x * rel[k] / den
                    charges[i] = zs[k]
            sp["H+"], charges["H+"] = h, 1
            sp["OH-"], charges["OH-"] = Kw * aw / (aH * gam.get("OH-", 1.0)), -1
            return sp

        def cb(logh, gam):
            sp = build(logh, gam)
            return sum(charges[i] * v for i, v in sp.items())

        gam = {}
        for it in range(300):
            f = lambda lh: cb(lh, gam)
            try:
                logh = brentq(f, -15, 1.5, xtol=1e-13)
            except ValueError:
                raise RuntimeError("Charge balance has no solution in the pH range -1.5 to 15.")
            sp = build(logh, gam)
            act = gfun(sp, charges, T, extra)
            new = {i: math.exp(max(-60.0, min(60.0, v))) for i, v in act["lng"].items()}
            aw = act["aw"]
            if max(abs(math.log(new[i] / gam.get(i, 1.0))) for i in new) < 1e-9 and it > 0:
                gam = new
                break
            w = 0.6 if it < 60 else 0.25                       # smaller steps when a mixture oscillates
            gam = {i: math.exp((1 - w) * math.log(gam.get(i, 1.0)) + w * math.log(new[i])) for i in new}
        else:
            raise RuntimeError(f"The {model} calculation did not settle for this mixture.")
        sp = build(logh, gam)
        I = act["I"]
        pH = -math.log10(sp["H+"] * gam["H+"])
        trace = [
            ("Ionic strength", "I = 1/2 sum(m_i z_i^2)  (molal scale)", f"I = {I:.5g} mol/kg"),
            ("Temperature dependence of pKa", "pK(T) = pK25 + dH/(R ln10) (1/T - 1/298.15)",
             "; ".join(f"{n}: " + ", ".join(f"{p:.3f}" for p in pk) for n, _, _, _, pk in systems) or "no weak acids present"),
            ("Mass action for each acid step", "a_H a_(k+1) / a_k = K_k  ->  m_(k+1)/m_k = K_k g_k / (a_H g_(k+1))",
             "speciation fractions from the products of these ratios"),
            ("Water autoionization", "a_H a_OH = Kw a_w", f"pKw({T:g} C) = {pKw(T+273.15):.3f}, a_w = {aw:.4f}"),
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
        conj = {i for _, _, ids, _, _ in systems for i in ids if i not in ("HSO4-", "SO4-2")} | {p["id"] for _, pl in polys.values() for p in pl}
        sulfate = self.acids.get(SW_SALT, 0) > 0
        return {"molality": sp, "gamma": gam, "charges": charges, "I": I, "pH": pH, "trace": trace, "conj": conj,
                "pH_total": -math.log10(sp["H+"] + sp.get("HSO4-", 0.0)) if sulfate else None,
                "model": model, "A": A, "Kw": Kw, "systems": sys_info, "phi": act.get("phi"), "a_w": aw, "F": act.get("F")}

    def _own_pitzer(self):
        """Pitzer values a visitor added to the locker: they take priority over the built-in table."""
        return {k: (r["beta0"], r["beta1"], r.get("beta2", 0.0), r["Cphi"], None) for k, r in self.locker.data["binary"].items()
                if r.get("added") != "seed"}

    def _cover(self, model, r):
        return activity.coverage(model, r["molality"], r["charges"], r["conj"], self._own_pitzer())

    def _pick(self, w_kg):
        """(core result, reason) for the best model. Depends only on the contents and temperature."""
        d = self._solve(w_kg, "Davies")
        if d["I"] < DILUTE_I:
            return d, f"the solution is dilute (below {DILUTE_I:g} mol/kg)"
        share, miss = self._cover("Pitzer", d)
        if share >= COVER:
            try:
                return self._solve(w_kg, "Pitzer"), "published Pitzer constants cover the main ions"
            except RuntimeError:
                why = "the Pitzer calculation did not settle"
        else:
            c, a, _ = miss[0]
            why = f"this app has no Pitzer constants for {c} with {a}"
        return self._solve(w_kg, "SIT"), why

    def _confidence(self, r):
        """(label, share of interactions without published constants, those pairs)."""
        I, dT, model = r["I"], abs(self.T - 25.0), r["model"]
        share, miss = self._cover(model, r)
        z, m = r["charges"], r["molality"]
        big = I > 0 and sum(0.5 * v * z[i] ** 2 for i, v in m.items() if abs(z[i]) >= 4) / I > 0.1
        order = ["good", "estimated", "low", "unreliable"]
        if model == "Davies":
            k = 0 if I <= 0.1 else 1 if I <= 0.5 else 2 if I <= 2 else 3
        elif model == "Pitzer":
            k = 2 if I > 6 or share < 0.8 else 1 if share < COVER or self._lone_acids(r) else 0
        else:
            # Borrowed values were within 0.13 log unit of Pitzer at 1-2 mol/kg for the salts that could be tested; left-out ones were up to 0.5 off.
            zero = sum(p[2] for p in miss if activity.sit_eps(p[0], p[1])[2] == "none")
            k = 2 if I > 3.5 or zero > 0.2 or (I > 2 and share < 0.5) else 0 if I <= 0.3 and share >= 0.9 else 1
        if big:
            k = max(k, 1 if I < 0.1 else 2)
        if model != "Davies":
            k = max(k, 0 if dT <= 10 else 1 if dT <= 25 else 2)
        return order[k], 1 - share, miss

    def _lone_acids(self, r):
        """Ions of the weak acids present (over 1 % of that acid) with no Pitzer constant for the main cation. They are minor in the
        ion balance but help set the pH."""
        z, m, own = r["charges"], r["molality"], self._own_pitzer()
        cats = [i for i in m if z[i] > 0 and i != "H+"]
        if not cats:
            return []
        c = max(cats, key=lambda i: m[i] * z[i])
        out = []
        for name, tot, ids, zs, _ in self._acid_systems():
            for i in ids:
                if z.get(i, 0) < 0 and m.get(i, 0) > 0.01 * tot / (self.water_g / 1000.0) and m[i] > 1e-6 and not activity.ca_params(c, i, own):
                    out.append(i)
        return out

    def compare(self):
        """pH and ionic strength from every model, for the side-by-side table."""
        w = self.water_g / 1000.0
        out = {}
        for k in ("Pitzer", "SIT", "Davies"):
            try:
                r = self._solve(w, k)
                out[k] = {"pH": r["pH"], "ph_scales": ph_scales.scales(r["pH"], r["molality"], self.mass_fraction_dissolved()), "I": r["I"], "confidence": self._confidence(r)[0], "gamma": r["gamma"], "molality": r["molality"], "core": r}
            except RuntimeError as e:
                out[k] = {"error": str(e)}
        return out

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
        if self.model_choice == "auto" or _calibrating:
            res, why = self._pick(w_kg)
        else:
            res, why = self._solve(w_kg, self.model_choice), "you chose it"
        I = res["I"]
        m = res["molality"]
        dens = self.density()
        conc = {i: v * w_kg / (self.volume_mL() / 1000.0) for i, v in m.items() if v > 1e-12}
        kappa_raw = self.conductivity(conc, I)
        kappa = kappa_raw * self.kappa_factor

        conf, gap, gap_pairs = self._confidence(res)
        conf_note = f"Ionic strength {I:.3g} mol/kg. Used because {why}."
        vol = self.volume_mL()

        rows = []
        for i, v in sorted(m.items(), key=lambda kv: -kv[1]):
            if v < 1e-12 and i not in ("H+", "OH-"):
                continue
            c_i = v * w_kg / (self.volume_mL() / 1000.0)
            try:
                mass_i = c_i * species_mass(i)        # g/L
            except Exception:
                mass_i = float("nan")
            rows.append({"species": i, "charge": res["charges"].get(i, 0), "mol/L": c_i, "mol/kg water": v,
                         "mass conc. (mg/L)": mass_i * 1000.0, "activity coeff.": res["gamma"].get(i, 1.0)})
        ph = ph_scales.scales(res["pH"], m, self.mass_fraction_dissolved())
        out = {"pH": res["pH"], "pH_total": ph["Total"] if res["pH_total"] is not None else None, "ph_scales": ph, "I": I, "I_molar": I * w_kg / (vol / 1000.0), "kappa_mScm": kappa, "kappa_raw": kappa_raw,
               "volume_mL": vol, "density": dens, "model": res["model"], "confidence": conf, "conf_note": conf_note,
               "species": rows, "gap": gap, "gap_pairs": gap_pairs, "lone": self._lone_acids(res) if res["model"] == "Pitzer" else [], "why": why, "auto": self.model_choice == "auto", "trace": list(res["trace"]),
               "T": self.T,
               "totals": {k: v / w_kg for k, v in {**self.ions, **self.acids}.items() if v > 0},
               "has_sulfate": self.acids.get(SW_SALT, 0) > 0, "water_kg": w_kg, "kappa_factor": self.kappa_factor, "fill": self.fill_info,
               "air": self.air, "open_air": self.open_air, "heat_from": self.heat_from, "saturation": None if _calibrating else self._saturation(res)}
        out["trace"].append(("Conductivity", "kappa = sum_i lambda0_i c_i * r(I) * [1 + 0.02 (T-25)];  r = 1 - 0.6565 sqrt(I)/(1 + 1.045 sqrt(I))",
                             f"kappa = {kappa:.4g} mS/cm" + (f" (after PSS-78 calibration x {self.kappa_factor:.3f})" if self.kappa_factor != 1 else "")))
        out["trace"].append(("Volume", "rho = rho_water(T) + 0.75 (g dissolved / kg solution);  V = mass / rho",
                             f"rho = {dens:.1f} kg/m3, V = {vol:.1f} mL"))
        terms = [(i, self.store.ion(i)["lambda0"], conc[i]) for i in conc
                 if i in self.store.data["ions"] and self.store.ion(i)["lambda0"]]
        r_I = r_conductivity(I)
        tfac = 1 + 0.02 * (self.T - 25.0)
        out["density_g_mL"] = dens / 1000.0
        out["T0"] = self.T0
        out["dT_total"] = self.T - self.T_ref
        out["adds"] = [dict(a) for a in self.adds]
        out["heat_missing"] = [a["compound"] for a in self.adds if a["dH"] is None]
        out["calc"] = {"T": self.T, "T_K": self.T + 273.15, "T0": self.T_ref, "w_kg": w_kg, "V_mL": vol, "rho": dens / 1000.0,
                       "rho_w": water_density(self.T) / 1000.0, "water_g": self.water_g, "dissolved_g": self.dissolved_g,
                       "frac": self.mass_fraction_dissolved(), "cp": cp_solution(self.mass_fraction_dissolved()),
                       "A": res.get("A"), "Kw": res.get("Kw"), "systems": res.get("systems") or [],
                       "phi": res.get("phi"), "a_w": res.get("a_w"), "F": res.get("F"),
                       "kappa_terms": terms, "kappa0": sum(l * c for _, l, c in terms), "r_I": r_I, "tfac": tfac,
                       "kf": self.kappa_factor, "kappa": kappa, "molality": dict(m), "charges": dict(res["charges"]),
                       "gamma": dict(res["gamma"]), "I": I, "pH": res["pH"], "conc": conc}
        out["calc"]["inter"] = activity.interactions(res["model"], m, res["charges"], res["conj"], self._own_pitzer())
        from references import used
        out["uses"], out["methods"] = used(out, self, [res])
        from messages import build
        out["messages"] = build(out, self)
        out["warnings"] = [f"{g['title']}. {g['text']}" for g in out["messages"]]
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
