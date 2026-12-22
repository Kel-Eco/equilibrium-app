"""Acid-base equilibrium engine with a chemical locker and a step-by-step equation trace.

Model: polyprotic acids (and their conjugate bases), optional strong-base cation
(e.g. Na+ from NaOH) and strong-acid anion (e.g. Cl- from HCl), Davies activity
coefficients, van 't Hoff temperature correction, iterative ionic strength.
"""
import json
import math
from dataclasses import dataclass, field
from scipy.optimize import brentq

R = 8.314462618  # J/mol/K

# ---------------------------------------------------------------- locker
from locker import Locker, LockerError  # noqa: E402

locker = Locker("locker.json")  # persistent; grows as users add chemicals


def search_locker(query: str):
    return [name for kind, name in locker.search(query, kinds=("acids",))]


# ---------------------------------------------------------------- physics
def pKw(T):  # T in K
    return 4470.99 / T - 6.0875 + 0.01706 * T


def debye_A(Tc):  # approximate Debye-Hueckel A, 0-60 C
    return 0.4918 + 6.6097e-4 * (Tc - 25) + 5.0e-6 * (Tc - 25) ** 2


def davies_log_gamma(z, I, A):
    return -A * z * z * (math.sqrt(I) / (1 + math.sqrt(I)) - 0.3 * I)


def pKa_at_T(pKa25, dH_kJ, Tc):
    T = Tc + 273.15
    lnK25 = -pKa25 * math.log(10)
    lnK = lnK25 - (dH_kJ * 1000 / R) * (1 / T - 1 / 298.15)
    return -lnK / math.log(10)


@dataclass
class Result:
    pH: float
    I: float
    temp_C: float
    species: dict
    gammas: dict
    trace: list = field(default_factory=list)


def solve(acids, temp_C=25.0, c_cation=0.0, c_anion=0.0, cation_z=1, anion_z=1):
    """acids: list of (locker_name, total_conc_M). Returns Result with equation trace."""
    T = temp_C + 273.15
    A = debye_A(temp_C)
    pkw = pKw(T)
    Kw = 10 ** -pkw

    # temperature-corrected thermodynamic constants for each acid
    acid_data = []
    for name, C in acids:
        d = locker.acid_record(name)
        pk = [pKa_at_T(p, h, temp_C) for p, h in zip(d["pKa"], d["dH"])]
        top = d.get("top_charge", 0)
        # species i = fully protonated minus i protons: charge top - i
        zs = [top - i for i in range(d["n"] + 1)]
        acid_data.append((name, C, pk, zs))

    def speciate(pH, I):
        aH = 10 ** -pH
        g = lambda z: 10 ** davies_log_gamma(z, I, A)
        out, charge_sum = {}, 0.0
        for name, C, pk, zs in acid_data:
            # relative conc ratios r_i = [species i]/[species 0]
            rel = [1.0]
            for i in range(1, len(zs)):
                Ka = 10 ** -pk[i - 1]
                ratio = Ka * g(zs[i - 1]) / (aH * g(zs[i]))
                rel.append(rel[-1] * ratio)
            tot = sum(rel)
            for i, r in enumerate(rel):
                c = C * r / tot
                out[f"{name} (z={zs[i]:+d}, -{i}H+)"] = (c, zs[i])
                charge_sum += zs[i] * c
        return out, charge_sum, g

    I = 0.0
    for _ in range(100):
        def charge_balance(pH):
            sp, cs, g = speciate(pH, I)
            aH = 10 ** -pH
            H = aH / g(1)
            OH = Kw / aH / g(-1)
            return H - OH + cation_z * c_cation - anion_z * c_anion + cs

        pH = brentq(charge_balance, -1, 15, xtol=1e-12)
        sp, cs, g = speciate(pH, I)
        aH = 10 ** -pH
        H, OH = aH / g(1), Kw / aH / g(-1)
        I_new = 0.5 * (H + OH + cation_z**2 * c_cation + anion_z**2 * c_anion
                       + sum(c * z * z for c, z in sp.values()))
        if abs(I_new - I) < 1e-12:
            break
        I = I_new

    species = {k: c for k, (c, z) in sp.items()}
    species["H+"], species["OH-"] = H, OH
    gammas = {"H+": g(1), "OH-": g(-1)}

    trace = [
        ("Ionic strength", r"I = 1/2 * sum(c_i * z_i^2)", f"I = {I:.5g} M"),
        ("Davies activity coeff.", r"log10(gamma_i) = -A z_i^2 [ sqrt(I)/(1+sqrt(I)) - 0.3 I ]",
         f"A = {A:.4f} at {temp_C:g} C; gamma(H+) = {g(1):.4f}"),
        ("Water autoionization", r"pKw = 4470.99/T - 6.0875 + 0.01706*T", f"pKw = {pkw:.3f} at {T:.2f} K"),
        ("van 't Hoff", r"ln K(T) = ln K(298.15) - (dH/R)(1/T - 1/298.15)",
         "; ".join(f"{n}: pKa = " + ", ".join(f"{p:.3f}" for p in pk) for n, _, pk, _ in acid_data)),
        ("Mixed-constant ratio", r"[S_i]/[S_(i-1)] = Ka_i * gamma_(i-1) / (a_H * gamma_i)", "applied to each step"),
        ("Mass balance", r"C_T = sum_i [S_i]", ", ".join(f"{n}: {C:g} M" for n, C, _, _ in acid_data)),
        ("Charge balance", r"[H+] - [OH-] + z+C+ - z-C- + sum(z_i [S_i]) = 0", "solved for pH (Brent's method)"),
        ("pH definition", r"pH = -log10(a_H+)", f"pH = {pH:.4f}"),
    ]
    return Result(pH, I, temp_C, species, gammas, trace)


if __name__ == "__main__":
    print(search_locker("acid"))
    r = solve([("acetic acid", 0.1)], temp_C=25)
    print(f"0.1 M acetic acid: pH={r.pH:.3f}, I={r.I:.5f}")
    r = solve([("phosphoric acid", 0.05)], temp_C=25, c_cation=0.075)
    print(f"0.05 M H3PO4 + 0.075 M NaOH: pH={r.pH:.3f}")
    for step in r.trace:
        print(f"- {step[0]}: {step[1]}  ->  {step[2]}")
