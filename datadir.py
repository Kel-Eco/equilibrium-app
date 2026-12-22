"""Where the app keeps its data files (locker.json, compounds.json, solutions.json).

- On a computer: next to the app, as before (or the folder named in the EQ_DATA_DIR environment variable).
- In the browser version (Pyodide): /home/pyodide/eqdata, which the page mounts as browser storage (IndexedDB), so the locker and
  saved solutions survive closing the tab on the same device and browser."""
import os
import sys


def data_dir():
    d = os.environ.get("EQ_DATA_DIR")
    if not d:
        d = "/home/pyodide/eqdata" if sys.platform == "emscripten" else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(d, exist_ok=True)
    return d


def path(name):
    return os.path.join(data_dir(), name)
