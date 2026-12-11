#!/usr/bin/env python3

from spinspg.group import get_primitive_spin_symmetry, get_symmetry_with_cell
import pymatgen.core.structure
import pymatgen.symmetry
import sys
import numpy as np
import spglib
import os
import copy
import spinspg

from spgrep.pointgroup import pg_dataset
import copy
import numpy as np
import spinspg
from spinspg.group import get_primitive_spin_symmetry, get_symmetry_with_cell
import spglib
import spinspg.pointgroup

m3m_labels = [
    "1",
    r"2_{001}",
    r"2_{010}",
    r"2_{100}",
    r"3^{+}_{111}",
    r"3^{+}_{\overline{1}1\overline{1}}",
    r"3^{+}_{1\overline{1}\overline{1}}",
    r"3^{+}_{\overline{1}\overline{1}1}",
    r"3^{-}_{111}",
    r"3^{-}_{1\overline{1}\overline{1}}",
    r"3^{-}_{\overline{1}\overline{1}1}",
    r"3^{-}_{\overline{1}1\overline{1}}",
    r"2_{110}",
    r"2_{1\overline{1}0}",
    r"4^{-}_{001}",
    r"4^{+}_{001}",
    r"4^{-}_{100}",
    r"2_{011}",
    r"2_{01\overline{1}}",
    r"4^{+}_{100}",
    r"4^{+}_{010}",
    r"2_{101}",
    r"4^{-}_{010}",
    r"2_{\overline{1}01}",
    # 24-
    r"\overline{1}",
    r"m_{001}",
    r"m_{010}",
    r"m_{100}",
    r"\overline{3}^{+}_{111}",
    r"\overline{3}^{+}_{\overline{1}1\overline{1}}",
    r"\overline{3}^{+}_{1\overline{1}\overline{1}}",
    r"\overline{3}^{+}_{\overline{1}\overline{1}1}",
    r"\overline{3}^{-}_{111}",
    r"\overline{3}^{-}_{1\overline{1}\overline{1}}",
    r"\overline{3}^{-}_{\overline{1}\overline{1}1}",
    r"\overline{3}^{-}_{\overline{1}1\overline{1}}",
    r"m_{110}",
    r"m_{1\overline{1}0}",
    r"\overline{4}^{-}_{001}",
    r"\overline{4}^{+}_{001}",
    r"\overline{4}^{-}_{100}",
    r"m_{011}",
    r"m_{01\overline{1}}",
    r"\overline{4}^{+}_{100}",
    r"\overline{4}^{+}_{010}",
    r"m_{101}",
    r"\overline{4}^{-}_{010}",
    r"m_{\overline{1}01}",
]

m3m_ops = [
    ((1, 0, 0), (0, 1, 0), (0, 0, 1)),     #  0: 1
    ((-1, 0, 0), (0, -1, 0), (0, 0, 1)),   #  1: 2_001
    ((-1, 0, 0), (0, 1, 0), (0, 0, -1)),   #  2: 2_010
    ((1, 0, 0), (0, -1, 0), (0, 0, -1)),   #  3: 2_100
    ((0, 0, 1), (1, 0, 0), (0, 1, 0)),     #  4: 3^+_111
    ((0, 0, 1), (-1, 0, 0), (0, -1, 0)),   #  5: 3^+_-11-1
    ((0, 0, -1), (-1, 0, 0), (0, 1, 0)),   #  6: 3^+_1-1-1
    ((0, 0, -1), (1, 0, 0), (0, -1, 0)),   #  7: 3^+_-1-11
    ((0, 1, 0), (0, 0, 1), (1, 0, 0)),     #  8: 3^-_111
    ((0, -1, 0), (0, 0, 1), (-1, 0, 0)),   #  9: 3^-_1-1-1
    ((0, 1, 0), (0, 0, -1), (-1, 0, 0)),   # 10: 3^-_-1-11
    ((0, -1, 0), (0, 0, -1), (1, 0, 0)),   # 11: 3^-_-11-1
    ((0, 1, 0), (1, 0, 0), (0, 0, -1)),    # 12: 2_110
    ((0, -1, 0), (-1, 0, 0), (0, 0, -1)),  # 13: 2_1-10
    ((0, 1, 0), (-1, 0, 0), (0, 0, 1)),    # 14: 4^-_001
    ((0, -1, 0), (1, 0, 0), (0, 0, 1)),    # 15: 4^+_001
    ((1, 0, 0), (0, 0, 1), (0, -1, 0)),    # 16: 4^-_100
    ((-1, 0, 0), (0, 0, 1), (0, 1, 0)),    # 17: 2_011
    ((-1, 0, 0), (0, 0, -1), (0, -1, 0)),  # 18: 2_01-1
    ((1, 0, 0), (0, 0, -1), (0, 1, 0)),    # 19: 4^+_100
    ((0, 0, 1), (0, 1, 0), (-1, 0, 0)),    # 20: 4^+_010
    ((0, 0, 1), (0, -1, 0), (1, 0, 0)),    # 21: 2_101
    ((0, 0, -1), (0, 1, 0), (1, 0, 0)),    # 22: 4^-_010
    ((0, 0, -1), (0, -1, 0), (-1, 0, 0)),  # 23: 2_-101
    ((-1, 0, 0), (0, -1, 0), (0, 0, -1)),  # 24: -1
    ((1, 0, 0), (0, 1, 0), (0, 0, -1)),    # 25: m_001
    ((1, 0, 0), (0, -1, 0), (0, 0, 1)),    # 26: m_010
    ((-1, 0, 0), (0, 1, 0), (0, 0, 1)),    # 27: m_100
    ((0, 0, -1), (-1, 0, 0), (0, -1, 0)),  # 28: -3^+_111
    ((0, 0, -1), (1, 0, 0), (0, 1, 0)),    # 29: -3^+_-11-1
    ((0, 0, 1), (1, 0, 0), (0, -1, 0)),    # 30: -3^+_1-1-1
    ((0, 0, 1), (-1, 0, 0), (0, 1, 0)),    # 31: -3^+_-1-11
    ((0, -1, 0), (0, 0, -1), (-1, 0, 0)),  # 32: -3^-_111
    ((0, 1, 0), (0, 0, -1), (1, 0, 0)),    # 33: -3^-_1-1-1
    ((0, -1, 0), (0, 0, 1), (1, 0, 0)),    # 34: -3^-_-1-11
    ((0, 1, 0), (0, 0, 1), (-1, 0, 0)),    # 35: -3^-_-11-1
    ((0, -1, 0), (-1, 0, 0), (0, 0, 1)),   # 36: m_110
    ((0, 1, 0), (1, 0, 0), (0, 0, 1)),     # 37: m_1-10
    ((0, -1, 0), (1, 0, 0), (0, 0, -1)),   # 38: -4^-_001
    ((0, 1, 0), (-1, 0, 0), (0, 0, -1)),   # 39: -4^+_001
    ((-1, 0, 0), (0, 0, -1), (0, 1, 0)),   # 40: -4^-_100
    ((1, 0, 0), (0, 0, -1), (0, -1, 0)),   # 41: m_011
    ((1, 0, 0), (0, 0, 1), (0, 1, 0)),     # 42: m_01-1
    ((-1, 0, 0), (0, 0, 1), (0, -1, 0)),   # 43: -4^+_100
    ((0, 0, -1), (0, -1, 0), (1, 0, 0)),   # 44: -4^+_010
    ((0, 0, -1), (0, 1, 0), (-1, 0, 0)),   # 45: m_101
    ((0, 0, 1), (0, -1, 0), (-1, 0, 0)),   # 46: -4^-_010
    ((0, 0, 1), (0, 1, 0), (1, 0, 0)),     # 47: m_-101
]

_6mmm_labels = [
    "1",
    r"3^{+}",
    r"3^{-}",
    r"2_{001}",
    r"6^{-}",
    r"6^{+}",
    r"2_{110}",
    r"2_{100}",
    r"2_{010}",
    r"2_{1\overline{1}0}",
    r"2_{120}",
    r"2_{210}",
    r"\overline{1}",
    r"\overline{3}^{+}",
    r"\overline{3}^{-}",
    r"m_{001}",
    r"\overline{6}^{-}",
    r"\overline{6}^{+}",
    r"m_{110}",
    r"m_{100}",
    r"m_{010}",
    r"m_{1\overline{1}0}",
    r"m_{120}",
    r"m_{210}"
]

_6mmm_ops = [
    ((1, 0, 0), (0, 1, 0), (0, 0, 1)),     #  0: 1
    ((0, -1, 0), (1, -1, 0), (0, 0, 1)),   #  1: 3^+
    ((-1, 1, 0), (-1, 0, 0), (0, 0, 1)),   #  2: 3^-
    ((-1, 0, 0), (0, -1, 0), (0, 0, 1)),   #  3: 2_001
    ((0, 1, 0), (-1, 1, 0), (0, 0, 1)),    #  4: 6^-
    ((1, -1, 0), (1, 0, 0), (0, 0, 1)),    #  5: 6^+
    ((0, 1, 0), (1, 0, 0), (0, 0, -1)),    #  6: 2_110
    ((1, -1, 0), (0, -1, 0), (0, 0, -1)),  #  7: 2_100
    ((-1, 0, 0), (-1, 1, 0), (0, 0, -1)),  #  8: 2_010
    ((0, -1, 0), (-1, 0, 0), (0, 0, -1)),  #  9: 2_1-10
    ((-1, 1, 0), (0, 1, 0), (0, 0, -1)),   # 10: 2_120
    ((1, 0, 0), (1, -1, 0), (0, 0, -1)),   # 11: 2_210
    ((-1, 0, 0), (0, -1, 0), (0, 0, -1)),  # 12: -1
    ((0, 1, 0), (-1, 1, 0), (0, 0, -1)),   # 13: -3^+
    ((1, -1, 0), (1, 0, 0), (0, 0, -1)),   # 14: -3^-
    ((1, 0, 0), (0, 1, 0), (0, 0, -1)),    # 15: m_001
    ((0, -1, 0), (1, -1, 0), (0, 0, -1)),  # 16: -6^-
    ((-1, 1, 0), (-1, 0, 0), (0, 0, -1)),  # 17: -6^+
    ((0, -1, 0), (-1, 0, 0), (0, 0, 1)),   # 18: m_110
    ((-1, 1, 0), (0, 1, 0), (0, 0, 1)),    # 19: m_100
    ((1, 0, 0), (1, -1, 0), (0, 0, 1)),    # 20: m_010
    ((0, 1, 0), (1, 0, 0), (0, 0, 1)),     # 21: m_1-10
    ((1, -1, 0), (0, -1, 0), (0, 0, 1)),   # 22: m_120
    ((-1, 0, 0), (-1, 1, 0), (0, 0, 1)),   # 23: m_210
]

def get_op_label(opA):
    for idx, opB in enumerate(m3m_ops):
        if np.allclose(opA, opB):
            return m3m_labels[idx]

    for idx, opB in enumerate(_6mmm_ops):
        if np.allclose(opA, opB):
            return _6mmm_labels[idx]
    return "??"


def get_mpg_op_label(op):
    rot, trans, tr = op
    tr_str = "'" if tr else ""
    if not trans is None:
        return "{{{}{} | t({:.3f},{:.3f},{:.3f})}}".format(get_op_label(rot), tr_str, trans[0], trans[1], trans[2])
    else:
        return "{{{}{}}}".format(get_op_label(rot), tr_str)

def print_op(op):
    rot, trans, tr = op
    tr_str = "'" if tr else ""
    res = "[{}\t{}\t{}\t|\t{:.3f}]{}\n[{}\t{}\t{}\t|\t{:.3f}]\n[{}\t{}\t{}\t|\t{:.3f}]".format(
        rot[0][0], rot[0][1], rot[0][2], trans[0], tr_str,
        rot[1][0], rot[1][1], rot[1][2], trans[1],
        rot[2][0], rot[2][1], rot[2][2], trans[2],
    )
    return res

def get_mpg(structure, symprec):
    spg_anal = pymatgen.symmetry.analyzer.SpacegroupAnalyzer(structure)

    basis = structure.lattice.matrix
    species = [site.as_dict()['species'][0]['element'] for site in structure.sites]
    spec_order = sorted(set(species))
    numbers = [spec_order.index(s) for s in species]
    positions = [site.frac_coords for site in structure.sites]
    magmoms = np.array([magmom.moment for magmom in structure.site_properties['magmom']])
    cell = (basis, positions, numbers, magmoms)

    ds = spglib.get_magnetic_symmetry_dataset(cell, symprec=symprec)
    msg = spglib.get_magnetic_spacegroup_type(ds.uni_number)

    print("nonmagnetic spacegroup: {}, {}".format(spg_anal.get_space_group_number(), spg_anal.get_space_group_symbol()))
    print("nonmagnetic pointgroup: {}".format(spg_anal.get_point_group_symbol()))
    print("magnetic spacegroup: BNS={}, OG={}, type {}".format(msg.bns_number, msg.og_number, msg.type))
    print("Symmetry operations:")
    for op in zip(ds.rotations, ds.translations, ds.time_reversals):
        print(get_mpg_op_label(op))
    print("Full symmetry operation matrices:")
    for op in zip(ds.rotations, ds.translations, ds.time_reversals):
        print(print_op(op))
        print()
    print("\nFull spglib information:")
    print(ds)

if __name__ == "__main__":
    mcif = sys.argv[1]
    if len(sys.argv) > 2:
        symprec = float(sys.argv[2])
    else:
        symprec=1e-3

    structure = pymatgen.core.structure.Structure.from_file(mcif)

    get_mpg(structure, symprec)