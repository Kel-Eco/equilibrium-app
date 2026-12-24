"""Where the app keeps its data files (locker.json, compounds.json, solutions.json).

- On a Windows or Mac computer: next to the app (or the folder named in EQ_DATA_DIR), so saved work stays between runs.
- On a hosted Linux server (Streamlit Community Cloud): a private temporary folder for each visit, so visitors cannot see or
  overwrite each other's work. It is deleted later; the backup file in the app is how a visitor keeps things.
- In the browser version (Pyodide): /home/pyodide/eqdata, which the page mounts as browser storage.
"""
import os
import shutil
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PREFIX = "eqvisit_"


def is_private():
    """True when every visit gets its own folder."""
    return sys.platform.startswith("linux") and not os.environ.get("EQ_DATA_DIR")


def data_dir():
    d = os.environ.get("EQ_DATA_DIR") or ("/home/pyodide/eqdata" if sys.platform == "emscripten" else HERE)
    os.makedirs(d, exist_ok=True)
    return d


def path(name):
    return os.path.join(data_dir(), name)


def session_dir():
    """Folder for this visit: a fresh private copy of the starter files on a server, otherwise the normal data folder."""
    if not is_private():
        return data_dir()
    root = tempfile.gettempdir()
    for f in os.listdir(root):                       # clear out visits older than a day
        p = os.path.join(root, f)
        try:
            if f.startswith(PREFIX) and time.time() - os.path.getmtime(p) > 86400:
                shutil.rmtree(p, ignore_errors=True)
        except OSError:
            pass
    d = tempfile.mkdtemp(prefix=PREFIX)
    for f in ("locker.json", "compounds.json"):
        if os.path.exists(os.path.join(HERE, f)):
            shutil.copy(os.path.join(HERE, f), d)
    return d
