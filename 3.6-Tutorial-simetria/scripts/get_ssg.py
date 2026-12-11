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

atol=1e-3

def get_op_label(opA):
    for idx, opB in enumerate(m3m_ops):
        if np.allclose(opA, opB, atol=atol):
            return m3m_labels[idx]

    for idx, opB in enumerate(_6mmm_ops):
        if np.allclose(opA, opB, atol=atol):
            return _6mmm_labels[idx]
    return "??"


def get_spg_op_label(op, trans=None):
    srot, rot = op
    if not trans is None:
        return "[{} || {} | t({:.3f},{:.3f},{:.3f})]".format(get_op_label(srot), get_op_label(rot), trans[0], trans[1], trans[2])
    else:
        return "[{} || {}]".format(get_op_label(srot), get_op_label(rot))

def compose(op1, op2):
    spin_op1, spat_op1 = op1
    spin_op2, spat_op2 = op2
    return (spin_op1 @ spin_op2, spat_op1 @ spat_op2)

def equal(op1, op2):
    return np.allclose(op1[0], op2[0], atol=atol) and np.allclose(op1[1], op2[1], atol=atol)

def contains(group, op):
    for g_op in group:
        if equal(g_op, op):
            return True
    return False

def subgroup(super_gr, sub_gr):
    for sub_op in sub_gr:
        if not contains(super_gr, sub_op):
            return False
    return True

def contains_gr(grs, gr):
    for gr2 in grs:
        if equal_gr(gr2, gr):
            return True
    return False


def equal_gr(gr1, gr2):
    if len(gr1) != len(gr2):
        return False
    for op in gr1:
        if not contains(gr2, op):
            return False

    return True

def unique(ops):
    res = []
    for op in ops:
        if not contains(res, op):
            res.append(op)
    return res

def generate_group(gens):
    old_gr = [(np.identity(3), np.identity(3))]
    new_gr = copy.deepcopy(old_gr)
    added = True
    count = 0
    while added and count < 10:
        added = False
        for opA in old_gr:
            for opB in gens:
                new_op = compose(opA, opB)
                if not contains(new_gr, new_op):
                    new_gr.append(new_op)
                    added = True
        old_gr = copy.deepcopy(new_gr)
        count += 1

    if count == 10:
        print("generate_group count overflow")
    return old_gr

def choose_op(ops, R):
    R_sym, R_no, R_transmat = R
    R_invtransmat = np.linalg.inv(R_transmat)
    # 1. choose any spin-only operation
    for idx, (srot, rot) in enumerate(ops):
        if np.allclose(rot, np.identity(3), atol=atol):
            return idx

    # TODO remove
    # 1./2. maximise r
    for idx, (srot, rot) in enumerate(ops):
        if np.allclose(srot, np.identity(3), atol=atol):
            return idx


    # 2. choose R generator
    for princ_ax_id in range(len(pg_dataset[R_sym])):
        spatial_gens = [pg_dataset[R_sym][princ_ax_id][i] for i in spinspg.pointgroup.POINT_GROUP_GENERATORS[R_sym]]

        for idx, (srot, rot) in enumerate(ops):
            op = R_invtransmat@rot@R_transmat
            for gen in spatial_gens:
                if np.allclose(op, gen, atol=atol):
                    return idx

    # 2. choose R generator
    spatial_gens = [pg_dataset[R_sym][0][i] for i in spinspg.pointgroup.POINT_GROUP_GENERATORS[R_sym]]
    for idx, (srot, rot) in enumerate(ops):
        if contains(spatial_gens, rot):
            return idx

    return 0

def get_gens(spg):
  ops = unique(spg)
  srots, rots = list(zip(*ops))
  R = spglib.get_pointgroup(np.round(rots, 3))
  ng_ops = []
  gen_ops = []

  count = 0
  while len(ng_ops) < len(ops) and count < 20:
    can_add = []
    for op in ops:
      if not contains(ng_ops, op):
        can_add.append(op)

    chosen_idx = choose_op(can_add, R)
    new_op = can_add[chosen_idx]
    gen_ops.append(new_op)

    add_ops = [new_op]
    cur_op = new_op
    for i in range(5):
      cur_op = compose(cur_op, new_op)
      add_ops.append(cur_op)

    add_ops = unique(add_ops)

    next_ng_ops = copy.deepcopy(ng_ops)
    for add_op in add_ops:
      if not contains(next_ng_ops, add_op):
        next_ng_ops.append(add_op)

      for ng_op in ng_ops:
        ng_add_op = compose(ng_op, add_op)
        if not contains(next_ng_ops, ng_add_op):
          next_ng_ops.append(ng_add_op)
    ng_ops = next_ng_ops
    # print(len(ng_ops))
    count += 1
  if count == 20:
    print("get_gens count overflow")

  return gen_ops

def get_nontriv_conventional_gens(nontriv_spg):
   ops = unique(nontriv_spg)
   srots, rots = list(zip(*ops))

   R = spglib.get_pointgroup(np.round(rots, 3))
   R_sym, R_no, R_transmat = R
   R_invtransmat = np.linalg.inv(R_transmat)
   spatial_gens = [pg_dataset[R_sym][0][i] for i in spinspg.pointgroup.POINT_GROUP_GENERATORS[R_sym]]

   spg_gens = []
   for princ_ax_idx in range(len(pg_dataset[R_sym])):
      cur_spg_gens = []
      spatial_gens = [pg_dataset[R_sym][princ_ax_idx][i] for i in spinspg.pointgroup.POINT_GROUP_GENERATORS[R_sym]]
      for gen in spatial_gens:
         for idx, (srot, rot) in enumerate(ops):
            if np.allclose(gen, R_invtransmat@rot@R_transmat, atol=atol):
               cur_spg_gens.append((srot, rot))
               break
      if len(cur_spg_gens) > len(spg_gens):
         spg_gens = cur_spg_gens

   if len(spg_gens) < len(spatial_gens):
      print("ERROR: could not get all conventional generators")

   return spg_gens

def print_op(op):
    srot, rot, trans = op
    res = "[{}\t{}\t{}\t||\t{}\t{}\t{}\t|\t{:.3f}]\n[{}\t{}\t{}\t||\t{}\t{}\t{}\t|\t{:.3f}]\n[{}\t{}\t{}\t||\t{}\t{}\t{}\t|\t{:.3f}]".format(
        srot[0][0], srot[0][1], srot[0][2], rot[0][0], rot[0][1], rot[0][2], trans[0],
        srot[1][0], srot[1][1], srot[1][2], rot[1][0], rot[1][1], rot[1][2], trans[1],
        srot[2][0], srot[2][1], srot[2][2], rot[2][0], rot[2][1], rot[2][2], trans[2],
    )
    return res

def print_op_label(op):
    srot, rot, trans = op
    return get_spg_op_label((srot, rot), trans)

def get_spg(structure, symprec=1e-2):
    spg_anal = pymatgen.symmetry.analyzer.SpacegroupAnalyzer(structure)

    basis = structure.lattice.matrix
    species = [site.as_dict()['species'][0]['element'] for site in structure.sites]
    spec_order = sorted(set(species))
    numbers = [spec_order.index(s) for s in species]
    positions = np.array([site.frac_coords for site in structure.sites])
    magmoms = np.array([magmom.moment for magmom in structure.site_properties['magmom']])
    sog, rots, trans, srots = spinspg.get_spin_symmetry(np.array(basis), positions, np.array(numbers), magmoms, symprec=symprec)

    spg = list(zip(srots, rots))
    gens = get_gens(spg)

    spin_only_gens = []
    nontriv_gens = []
    for op in gens:
        srot, rot = op
        if not np.allclose(rot, np.identity(3), atol=atol):
            nontriv_gens.append(op)
        elif not np.allclose(srot, np.identity(3), atol=atol):
            spin_only_gens.append(op)

    nontriv_spg = generate_group(nontriv_gens)
    spin_only_spg = generate_group(spin_only_gens)

    spin_only_srots, spin_only_rots = list(zip(*spin_only_spg))
    nontriv_srots, nontriv_rots = list(zip(*nontriv_spg))

    r_rots = [np.identity(3)]
    for srot, rot in nontriv_spg:
        if np.allclose(srot, np.identity(3), atol=atol):
            r_rots.append(rot)

    # print("st_srots", spin_only_srots)

    nontriv_conv_gens = get_nontriv_conventional_gens(nontriv_spg)

    try:
        B_pg = spglib.get_pointgroup(np.around(nontriv_srots, 3))
    except:
        B_pg = ["ERR"]
    try:
        R_pg = spglib.get_pointgroup(np.around(nontriv_rots, 3))
    except:
        R_pg = ["ERR"]
    try:
        r_pg = spglib.get_pointgroup(np.around(r_rots, 3))
    except:
        r_pg = ["ERR"]
    try:
        st_pg = spglib.get_pointgroup(np.around(spin_only_srots, 3))
    except:
        st_pg = ["ERR"]

    try:
        nontriv_gen_labels = [get_spg_op_label(op) for op in nontriv_gens]
    except:
        nontriv_gen_labels = ["ERR"]

    try:
        nontriv_conv_gen_labels = [get_spg_op_label(op) for op in nontriv_conv_gens]
    except:
        nontriv_conv_gen_labels = ["ERR"]

    return (spg_anal.get_space_group_number(), spg_anal.get_space_group_symbol()), spg_anal.get_point_group_symbol(), sog, B_pg, R_pg, r_pg, st_pg, nontriv_gen_labels, nontriv_conv_gen_labels, list(zip(srots, rots, trans))

if __name__ == "__main__":
    mcif = sys.argv[1]
    if len(sys.argv) > 2:
        symprec = float(sys.argv[2])
    else:
        symprec = 1e-2

    structure = pymatgen.core.structure.Structure.from_file(mcif)
    spg_anal = pymatgen.symmetry.analyzer.SpacegroupAnalyzer(structure)

    spgres = get_spg(structure, symprec)

    print("nonmagnetic space group: ", spgres[0])
    print("nonmagnetic point group: ", spgres[1])
    print("spin-only group: ", spgres[2])
    print("B: ", spgres[3])
    print("R: ", spgres[4])
    print("r: ", spgres[5])
    print("spin-translation pg: ", spgres[6])
    print("nontrivial SPG generators: ", spgres[7])
    print("nontrivial SPG convential generators: ", spgres[8])
    print("all operations (labels): ", "\n".join([print_op_label(op) for op in spgres[9]]))
    print("all operations (matrices):\n", "\n\n".join([print_op(op) for op in spgres[9]]))

