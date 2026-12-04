"""Compile the LinResSims drug model (SBML regenerated from github.com/SPARCED/LinResSims input_files with the authors'
createModel.py up to the SBML step, antimony 2.12.0.1) with the emulator bundle's AMICI 1.0.1 into ext/model/LINRES_m."""
import os
import amici.sim.sundials  # noqa: F401
from amici.importers.sbml import SbmlImporter
H = os.path.dirname(os.path.abspath(__file__))
o = os.path.join(H, 'ext', 'model'); os.makedirs(o, exist_ok=True)
SbmlImporter(os.path.join(H, 'ext', 'linres', 'SPARCED.xml')).sbml2amici(
    'SPARCED', os.path.join(o, 'LINRES_m'), verbose=False, generate_sensitivity_code=False)
print('built')
