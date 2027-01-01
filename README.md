# KelEco Equilibrium Beaker

Copyright (c) 2026-2027 KelEco LLC. All rights reserved. See LICENSE.

Research and teaching tool: add acids, bases and salts to a virtual beaker and see species,
pH, ionic strength, conductivity, temperature and the equations behind each number.

Run locally: `pip install -r requirements.txt` then `streamlit run app.py`.

Constants: `checked_constants.py` lists every value that was compared with a published table and names the source. Anything
not listed there was entered from memory and must be checked before research use; the app names such values when a mixture uses them.

On a hosted server each visit has its own private copy of the lockers. Visitors keep their work with the backup file.

Heating, cooling and the sealed/open lid are in `solver.py` (`set_temperature`, `set_air`); the temperature graph is `temp_graph.py`.

Activity models (`activity.py`): Davies below 0.1 mol/kg, Pitzer when constants cover the main ions, otherwise SIT. The choice is
made again after every addition and can be fixed by hand. Interaction constants and their sources are in `ion_interactions.py`.
