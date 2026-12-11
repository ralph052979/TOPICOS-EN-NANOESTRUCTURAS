# Tutorial 3.6 · Análisis de simetría de materiales magnéticos

Tópicos avanzados en nanoestructuras. Material práctico de la presentación
`3.6-Analisis-de-simetria-tutorial.pptx`.

Con estos archivos se reproducen todos los ejemplos del tutorial: grupo espacial (SG),
grupo espacial magnético (MSG), grupo espacial de espín (SSG) y FINDSPINGROUP (`fsg`).

## 1. Instalación (una sola vez)

Opción A, conda (recomendada):

```bash
conda env create -f environment.yml      # crea el entorno "simetria"
conda activate simetria
fsg --version                            # debe responder: fsg 0.16.x
```

Opción B, venv + pip:

```bash
python3.11 -m venv ~/venvs/sym
source ~/venvs/sym/bin/activate
pip install -r requirements.txt
```

## 2. Ejecutar todos los ejemplos

```bash
cd 3.6-Tutorial-simetria
./run_all.sh                       # usa python3.11
PYTHON=python ./run_all.sh         # con el entorno conda activado
```

Las salidas quedan en `resultados/`. Compárelas con `resultados_referencia/`.
Al final se imprime este resumen:

```
Ejemplo          OSSG                 MSG (con SOC)                  Fase
01_Fe_FM         229.229.1.1.L        139.537 I4/mm'm' (type 3)      FM
02_Cr_AFM        229.221.2.1.L        128.410 P_I4/mnc (type 4)      AFM
03_MnF2          136.65.1.1.L         136.499 P4_2'/mnm' (type 3)    AFM(Altermagnet)
04_MnTe_a        194.164.1.1.L        63.457 Cmcm (type 1)           AFM(Altermagnet)
04_MnTe_c        194.164.1.1.L        194.268 P6_3'/m'm'c (type 3)   AFM(Altermagnet)
04_MnTe_perp     194.164.1.1.L        63.462 Cm'c'm (type 3)         AFM(Altermagnet)
```

## 3. Contenido

| Carpeta | Contenido | Qué ilustra |
|---|---|---|
| `scripts/` | `get_mcif.py`, `get_pg.py`, `get_mpg.py`, `get_ssg.py` | Herramientas del curso |
| `ejemplos/01_Fe_FM` | POSCAR, INCAR, KPOINTS, final.mcif | Ferromagneto |
| `ejemplos/02_Cr_AFM` | POSCAR, INCAR, KPOINTS, final.mcif | AFM de Kramers (bandas degeneradas) |
| `ejemplos/03_MnF2` | POSCAR, INCAR, KPOINTS, final.mcif | Altermagneto de onda d (hilo conductor) |
| `ejemplos/04_MnTe_*` | final.mcif (Néel ∥ c, ∥ a, ⊥ a) | Mismo SSG, distinto MSG; AHE solo para ⊥ a |
| `ejemplos/05_MnF2_ruido` | POSCAR, INCAR, final.mcif | Efecto de las tolerancias |
| `resultados_referencia/` | Salidas esperadas | Para verificar su instalación |

## 4. Comandos individuales

```bash
cd ejemplos/03_MnF2
python3.11 ../../scripts/get_pg.py  final.mcif 0.01    # grupo espacial
python3.11 ../../scripts/get_mpg.py final.mcif 1e-3    # grupo magnético
python3.11 ../../scripts/get_ssg.py final.mcif 1e-2    # grupo de espín

fsg POSCAR --space-tol 0.05 --mtol 0.01 --details      # lee MAGMOM del INCAR
fsg POSCAR --write-scif struct.scif                     # exporta spin-CIF
fsg final.mcif --details                                # desde el .mcif
fsg final.mcif --write-poscar-kpoints bands             # caminos k desdoblados
```

## 5. Con su propio cálculo de VASP

1. Use los INCAR, KPOINTS y POSCAR de `01_Fe_FM`, `02_Cr_AFM` o `03_MnF2` (clase 3.3).
   El POTCAR no se incluye: genérelo con su licencia de VASP.
2. Ejecute VASP en esa carpeta (`LORBIT = 11` es necesario para tener momentos por átomo).
3. Genere el `.mcif` con los momentos convergidos:
   ```bash
   python3.11 ../../scripts/get_mcif.py .     # escribe final.mcif
   ```
   `run_all.sh` hace este paso automáticamente si encuentra un `OUTCAR`.
4. Repita el análisis y compare con `resultados_referencia/`.

## 6. Notas

- Los archivos `final.mcif` incluidos tienen el formato de `get_mcif.py` (celda en P1 y
  momentos a lo largo de z). Los momentos son valores típicos, no de un cálculo concreto.
- `fsg POSCAR` toma los momentos del `MAGMOM` del `INCAR` de la misma carpeta, es decir,
  la semilla. Para los momentos convergidos use `final.mcif` (`get_mcif.py`).
- `get_ssg.py` pasa arreglos de numpy (`np.array`) a `spinspg`; las versiones recientes de
  `spinspg` lo requieren.
- Las tolerancias cambian el resultado (ver `05_MnF2_ruido`): pruebe siempre al menos dos.
- Probado con spglib 2.8, spinspg 0.5, pymatgen y findspingroup 0.16.5 (entorno conda `simetria`).
