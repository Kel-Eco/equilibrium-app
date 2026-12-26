"""Saturation state of calcite and aragonite: omega = ion activity product / solubility constant.

Solubility constants: Plummer and Busenberg (1982), 0-90 C. In seawater the product of model activity coefficients is less certain than
direct measurements, so solutions that start as seawater are scaled to match the solubility measured in seawater by Mucci (1983).
No solid is ever formed or removed; omega only says which way a solid would go.
"""
import math

MINERALS = ("calcite", "aragonite")
HIGH = 20.0                # calcite omega above which a warning says a real solution could turn cloudy


def log_K(mineral, T_C):
    T = T_C + 273.15
    a, c = {"calcite": (-171.9065, 2839.319), "aragonite": (-171.9773, 2903.293)}[mineral]
    return a - 0.077993 * T + c / T + 71.595 * math.log10(T)


def log_K_seawater(mineral, T_C, S):
    """Mucci (1983): total calcium x total carbonate at saturation, (mol per kg of seawater)^2. 5-40 C, salinity 5-44."""
    T, s = T_C + 273.15, math.sqrt(S)
    if mineral == "calcite":
        return log_K("calcite", T_C) + (-0.77712 + 0.0028426 * T + 178.34 / T) * s - 0.07711 * S + 0.0041249 * S * s
    return (-171.945 - 0.077993 * T + 2903.293 / T + 71.595 * math.log10(T)
            + (-0.068393 + 0.0017276 * T + 88.135 / T) * s - 0.10018 * S + 0.0059415 * S * s)


def product(sol):
    """Activity product of free Ca2+ and CO3 2- from a solver result, or 0."""
    m, g = sol["molality"], sol["gamma"]
    a = [m.get(i, 0.0) * g.get(i, 1.0) for i in ("Ca+2", "CO3-2")]
    return a[0] * a[1]


def seawater_factor(sol, T_C, S):
    """Per mineral: omega from the measured seawater solubility divided by omega from activities, for one solver result."""
    m, w = sol["molality"], 1 - S / 1000.0
    ca = (m["Ca+2"] + m.get("CaCO3", 0)) * w
    co3 = (m["CO3-2"] + m.get("CaCO3", 0) + m.get("MgCO3", 0)) * w
    return {k: ca * co3 / 10 ** log_K_seawater(k, T_C, S) / (product(sol) / 10 ** log_K(k, T_C)) for k in MINERALS}
