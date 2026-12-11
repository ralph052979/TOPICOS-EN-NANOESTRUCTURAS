#!/usr/bin/env python3
import pymatgen.io.vasp
import os
import pymatgen.io.cif
import sys
from pymatgen.electronic_structure.core import Magmom
import numpy as np

rundir=sys.argv[1]

outcar = pymatgen.io.vasp.Outcar(os.path.join(rundir, "OUTCAR"))
if os.path.exists(os.path.join(rundir, "CONTCAR")):
    poscar = pymatgen.io.vasp.inputs.Poscar.from_file(os.path.join(rundir, "CONTCAR"))
else:
    poscar = pymatgen.io.vasp.inputs.Poscar.from_file(os.path.join(rundir, "POSCAR"))

s = poscar.structure
magmoms = [Magmom(m['tot']) for m in outcar.magnetization]

if magmoms and np.max(np.abs(magmoms)) > 1e-4:
    write_magmoms = True
else:
    write_magmoms = False

if write_magmoms:
    for i in range(len(magmoms)):
        s.sites[i].properties["magmom"] = magmoms[i]

cw = pymatgen.io.cif.CifWriter(s, write_magmoms = write_magmoms)
cw.write_file(os.path.join(rundir, "final.mcif"))