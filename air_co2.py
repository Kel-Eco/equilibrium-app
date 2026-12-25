"""Carbon dioxide taken up from the air by water in equilibrium with it.

x (ppm in dry air) -> partial pressure in moist air at 1 atm -> fugacity -> dissolved CO2.
Solubility and virial coefficients: Weiss (1974). Water vapour pressure: Weiss and Price (1980).
"""
import math

AIR_PPM = 425.0            # NOAA global monthly mean, September 2026: 425.14 ppm (gml.noaa.gov/ccgg/trends/global.html)
R_ATM = 82.057             # cm3 atm / (mol K)


def vapour_pressure(T_C, S):
    """atm, above water of salinity S."""
    T = T_C + 273.15
    return math.exp(24.4543 - 67.4509 * 100 / T - 4.8489 * math.log(T / 100) - 0.000544 * S)


def K0(T_C, S):
    """mol CO2 per kg of solution per atm of fugacity."""
    t = (T_C + 273.15) / 100
    return math.exp(-60.2409 + 93.4517 / t + 23.3585 * math.log(t) + S * (0.023517 - 0.023656 * t + 0.0047036 * t * t))


def fugacity_factor(T_C):
    T = T_C + 273.15
    B = -1636.75 + 12.0408 * T - 3.27957e-2 * T ** 2 + 3.16528e-5 * T ** 3
    return math.exp((B + 2 * (57.7 - 0.118 * T)) / (R_ATM * T))


def dissolved(ppm, T_C, S):
    """dict with every step of the calculation; m = mol of dissolved CO2 per kg of water."""
    pw, k0, ff = vapour_pressure(T_C, S), K0(T_C, S), fugacity_factor(T_C)
    p = ppm * 1e-6 * (1 - pw)
    return {"ppm": ppm, "T": T_C, "S": S, "p_water": pw, "K0": k0, "p": p, "f": p * ff, "m": k0 * p * ff / (1 - S / 1000.0)}
