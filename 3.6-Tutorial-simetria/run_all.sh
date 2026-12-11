#!/usr/bin/env bash
# Tutorial 3.6 - Analisis de simetria de materiales magneticos
# Ejecuta todos los ejemplos y guarda las salidas en resultados/
#
# Uso:   ./run_all.sh
#        PYTHON=python3 ./run_all.sh      (otro interprete de Python)
set -u
PY=${PYTHON:-python3.11}
FSG=${FSG:-fsg}
export PYTHONWARNINGS=ignore
ROOT=$(cd "$(dirname "$0")" && pwd)
S=$ROOT/scripts
EX=$ROOT/ejemplos
OUT=$ROOT/resultados
mkdir -p "$OUT"

command -v "$PY"  >/dev/null || { echo "No se encuentra $PY (use PYTHON=...)"; exit 1; }
command -v "$FSG" >/dev/null || { echo "No se encuentra fsg: pip install findspingroup"; exit 1; }

run() { echo "\$ $*"; "$@" 2>&1; echo; }

# Paso 1 (opcional): si hay un calculo de VASP en la carpeta, regenerar final.mcif
for d in "$EX"/0[123]_*; do
  if [ -f "$d/OUTCAR" ]; then
    echo ">> $(basename "$d"): OUTCAR encontrado, regenerando final.mcif"
    "$PY" "$S/get_mcif.py" "$d"
  fi
done

# Pasos 2-5: Fe (FM), Cr (AFM), MnF2 (altermagneto)
for d in "$EX"/01_Fe_FM "$EX"/02_Cr_AFM "$EX"/03_MnF2; do
  n=$(basename "$d"); o="$OUT/$n"; mkdir -p "$o"
  echo ">> $n"
  ( cd "$d"
    run "$PY" "$S/get_pg.py"  final.mcif 0.01 > "$o/get_pg.txt"
    run "$PY" "$S/get_mpg.py" final.mcif 1e-3 > "$o/get_mpg.txt"
    run "$PY" "$S/get_ssg.py" final.mcif 1e-2 > "$o/get_ssg.txt"
    run "$FSG" final.mcif --details           > "$o/fsg_mcif.txt"
    run "$FSG" POSCAR --space-tol 0.05 --mtol 0.01 --details > "$o/fsg_poscar.txt"
  )
done

# MnF2: exportar .scif y POSCAR/KPOINTS con los caminos desdoblados
( cd "$EX/03_MnF2"
  run "$FSG" final.mcif --write-scif "$OUT/03_MnF2/struct.scif" > "$OUT/03_MnF2/fsg_scif.txt"
  run "$FSG" final.mcif --write-poscar-kpoints "$OUT/03_MnF2/bands" > "$OUT/03_MnF2/fsg_kpoints.txt" )

# MnTe: misma SSG, distinto MSG segun la direccion de Neel
for d in "$EX"/04_MnTe_*; do
  n=$(basename "$d"); o="$OUT/$n"; mkdir -p "$o"
  echo ">> $n"
  ( cd "$d"
    run "$PY" "$S/get_mpg.py" final.mcif 1e-3 > "$o/get_mpg.txt"
    run "$FSG" final.mcif --details           > "$o/fsg_mcif.txt" )
done

# Tolerancias: MnF2 con ruido numerico
o="$OUT/05_MnF2_ruido"; mkdir -p "$o"; echo ">> 05_MnF2_ruido"
( cd "$EX/05_MnF2_ruido"
  for opts in "" "--space-tol 0.05 --mtol 0.01" "--mtol 0.05" "--space-tol 0.0005 --mtol 0.05"; do
    run "$FSG" POSCAR $opts
  done > "$o/fsg_tolerancias.txt"
  for t in 1e-3 1e-2 5e-2; do
    run "$PY" "$S/get_mpg.py" final.mcif $t
  done > "$o/get_mpg_tolerancias.txt" )

# Resumen
{
  printf "%-16s %-20s %-30s %s\n" "Ejemplo" "OSSG" "MSG (con SOC)" "Fase"
  for f in "$OUT"/0[1234]_*/fsg_mcif.txt; do
    n=$(basename "$(dirname "$f")")
    ossg=$(grep -m1 "^Index:" "$f" | awk '{print $2}')
    msg=$(grep -m1 "^Magnetic space group:" "$f" | cut -d: -f2- | sed 's/^ //')
    ph=$(grep -m1 "^Magnetic phase:" "$f" | cut -d: -f2 | cut -d';' -f1 | sed 's/^ //')
    printf "%-16s %-20s %-30s %s\n" "$n" "$ossg" "$msg" "$ph"
  done
} > "$OUT/resumen.txt"
cat "$OUT/resumen.txt"
echo
echo "Listo. Salidas en: $OUT"
