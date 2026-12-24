"""Save and restore a visitor's own work (saved solutions and the chemicals or ions they added) as one JSON file."""
import json

KIND = "equilibrium-beaker-backup"
MAX_BYTES = 2_000_000


def dump(store, solstore):
    return json.dumps({"kind": KIND, "version": 1, "solutions": solstore.data["solutions"],
                       "ions": {k: v for k, v in store.data["ions"].items() if v.get("user")},
                       "compounds": {k: v for k, v in store.data["compounds"].items() if v.get("user")}}, indent=1, ensure_ascii=False)


def restore(text, store, solstore):
    """Add what the file holds; never overwrites. Returns (added names, skipped 'name: reason')."""
    if len(text) > MAX_BYTES:
        raise ValueError("The file is too large to be a backup from this app.")
    try:
        d = json.loads(text)
    except ValueError:
        raise ValueError("This is not a backup file from this app.")
    if not isinstance(d, dict) or d.get("kind") != KIND:
        raise ValueError("This is not a backup file from this app.")
    added, skipped = [], []
    for i, r in (d.get("ions") or {}).items():
        try:
            if i not in store.data["ions"]:
                store.add_ion(i, r["charge"], r["lambda0"], str(r["source"])); store.data["ions"][i]["user"] = True; added.append(i)
        except Exception as e:
            skipped.append(f"{i}: {e}")
    for n, c in (d.get("compounds") or {}).items():
        try:
            if n in store.data["compounds"]:
                skipped.append(f"{n}: already in the locker")
                continue
            store.add_compound(n, c["formula"], c["kind"], c["acids"], c["ions"], str(c["source"]), c["assay"], hazard=str(c.get("hazard") or ""))
            store.data["compounds"][n]["user"] = True; added.append(n)
        except Exception as e:
            skipped.append(f"{n}: {e}")
    for n, s in (d.get("solutions") or {}).items():
        try:
            if n in solstore.data["solutions"]:
                skipped.append(f"{n}: a saved solution already has this name")
                continue
            float(s["T0"]); float(s["fill"]["volume_mL"]); float(s["snapshot"]["pH"]); s["composition"]["water_g"]
            missing = [o["compound"] for o in s["recipe"] if o.get("compound") and o["compound"] not in store.data["compounds"]]
            if missing:
                raise ValueError("uses a chemical that is not in the locker (" + ", ".join(missing) + ")")
            solstore.data["solutions"][n] = s; added.append(n)
        except (KeyError, TypeError) as e:
            skipped.append(f"{n}: incomplete entry")
        except ValueError as e:
            skipped.append(f"{n}: {e}")
    if added:
        store.save(); solstore.save()
    return added, skipped
