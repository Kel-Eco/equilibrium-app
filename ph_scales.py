"""pH scales for seawater. All but the activity scale count H+ as a concentration, in mol per kg of solution."""
import math

ACTIVITY = "H\u207a activity"
SCALES = ("Total", "Seawater", "Free", ACTIVITY)
NODE = {"Total": "pH_total", "Seawater": "pH_sws", "Free": "pH_free", ACTIVITY: "pH"}
LABEL = {"Total": "pH (total scale)", "Seawater": "pH (seawater scale)", "Free": "pH (free scale)", ACTIVITY: "pH (\u2212log a\u2095)"}


def scales(pH, molality, frac):
    """frac: mass fraction of dissolved solids, which converts mol per kg of water to mol per kg of solution."""
    h, hso4, hf = molality["H+"], molality.get("HSO4-", 0.0), molality.get("HF", 0.0)
    p = lambda m: -math.log10(m * (1 - frac))
    return {"Total": p(h + hso4), "Seawater": p(h + hso4 + hf), "Free": p(h), ACTIVITY: pH}
