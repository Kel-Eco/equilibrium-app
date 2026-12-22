"""Saved, named solutions ("solution locker"). JSON file next to the app: solutions.json.

Each entry keeps (1) the recipe (fill + ordered additions) so it can be replayed and edited, (2) the composition
(totals per beaker) so it can be added to another beaker by volume as a reagent, and (3) a snapshot of the
calculated result at the time it was saved. The snapshot is only a record; the app recalculates when you reuse it."""
import json
import os
import tempfile
from datetime import datetime

from locker import _atomic_replace

HERE = os.path.dirname(os.path.abspath(__file__))


class SolutionError(ValueError):
    pass


class SolutionStore:
    def __init__(self, path=None):
        import datadir
        self.path = path or datadir.path("solutions.json")
        self.data = {"version": 1, "solutions": {}}
        if os.path.exists(self.path):
            with open(self.path, encoding="utf-8") as f:
                self.data = json.load(f)

    def save(self):
        d = os.path.dirname(os.path.abspath(self.path))
        fd, tmp = tempfile.mkstemp(dir=d, suffix=".tmp")
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=2, sort_keys=True)
        _atomic_replace(tmp, self.path)

    def names(self):
        return sorted(self.data["solutions"], key=str.lower)

    def get(self, name):
        if name not in self.data["solutions"]:
            raise SolutionError(f"Saved solution '{name}' was not found (was it deleted?).")
        return self.data["solutions"][name]

    def search(self, text):
        t = text.lower().strip()
        return [n for n in self.names() if t in n.lower() or t in self.data["solutions"][n].get("notes", "").lower()]

    def save_from_beaker(self, name, notes, beaker, result, overwrite=False):
        name = name.strip()
        if not name:
            raise SolutionError("Give the solution a name.")
        if name in self.data["solutions"] and not overwrite:
            raise SolutionError(f"'{name}' already exists. Tick overwrite, or choose another name.")
        if beaker.water_g <= 0 or not beaker.fill_info:
            raise SolutionError("The beaker is empty.")
        if any(op.get("mode") == "solution" and op.get("name") == name for op in beaker.recipe):
            raise SolutionError("This solution uses a saved solution of the same name; choose a different name.")
        self.data["solutions"][name] = {
            "name": name, "notes": notes.strip(), "created": datetime.now().isoformat(timespec="seconds"),
            "fill": dict(beaker.fill_info), "T0": beaker.T0, "recipe": [dict(o) for o in beaker.recipe],
            "composition": beaker.composition(), "components": sorted(beaker.components),
            "snapshot": {"pH": result["pH"], "I": result["I"], "kappa_mScm": result["kappa_mScm"], "T": result["T"],
                         "volume_mL": result["volume_mL"], "model": result["model"], "confidence": result["confidence"]},
        }
        self.save()

    def delete(self, name):
        self.data["solutions"].pop(name, None)
        self.save()
