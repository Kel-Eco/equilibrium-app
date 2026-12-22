"""Practical Salinity Scale 1978 (PSS-78) with the Hill et al. (1986) low-salinity extension.

Converts between conductivity and practical salinity at atmospheric pressure. Used for the
salinity / conductivity bar in the GUI. Valid for salinity about 0-42 and 0-35 C (the scale itself
is defined for 2-42; the extension covers 0-2).

Coefficients are the standard UNESCO (1981) values. They were checked here only by internal
consistency: sum(a_i) = 35, sum(b_i) = 0 and r_T(15 C) = 1.
"""
import math
from scipy.optimize import brentq

A = [0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081]
B = [0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144]
K = 0.0162
C_STD = 42.914          # mS/cm, standard seawater S = 35 at 15 C
_RT = [0.6766097, 2.00564e-2, 1.104259e-4, -6.9698e-7, 1.0031e-9]


def r_t(T):
    return sum(c * T**i for i, c in enumerate(_RT))


def salinity(C_mS_cm, T_C):
    """Practical salinity from conductivity (mS/cm) at temperature T_C (deg C)."""
    R = C_mS_cm / (C_STD * r_t(T_C))
    if R <= 0:
        return 0.0
    x = math.sqrt(R)
    f = (T_C - 15.0) / (1.0 + K * (T_C - 15.0))
    S = sum(a * x**i for i, a in enumerate(A)) + f * sum(b * x**i for i, b in enumerate(B))
    xx, y = 400.0 * R, 100.0 * R                      # Hill et al. (1986) extension below S = 2
    S -= A[0] / (1 + 1.5 * xx + xx**2) + B[0] * f / (1 + math.sqrt(y) + y**1.5)
    return S


def conductivity(S, T_C):
    """Conductivity (mS/cm) of seawater of practical salinity S at T_C."""
    if S <= 0:
        return 0.0
    return brentq(lambda c: salinity(c, T_C) - S, 1e-6, 120.0, xtol=1e-12)


if __name__ == "__main__":
    print("sum a =", round(sum(A), 6), " sum b =", round(sum(B), 6), " r_t(15) =", round(r_t(15), 6))
    print("S(42.914 mS/cm, 15 C) =", round(salinity(42.914, 15), 5))
    for T in (5, 15, 25):
        print(f"T={T:2d} C  S=35 -> {conductivity(35, T):.4f} mS/cm;  S=10 -> {conductivity(10, T):.4f};  S=1 -> {conductivity(1, T):.4f}")
    print("round trip S=27.3, 20 C:", round(salinity(conductivity(27.3, 20), 20), 6))
