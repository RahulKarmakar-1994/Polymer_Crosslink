## Citation

If you use this code, please cite the following papers:

```text
R. Karmakar, N. Venkatareddy, Himanshu, M. Valsecchi, P. K. Maiti,
S. Sastry, S. K. Kumar and T. K. Patra,
"Computer simulations of entropic cohesion in reversibly crosslinked polymers",
Soft Matter, 2025, 21, 348-355.
https://doi.org/10.1039/D4SM01161A

R. Karmakar, S. Sastry, S. K. Kumar and T. K. Patra,
"Rouse mode analysis of chain relaxation in reversibly crosslinked polymer melts",
Physical Chemistry Chemical Physics, 2025, 27, 6777-6785.
https://doi.org/10.1039/D5CP00632E

A. S. Chankapure, R. Karmakar, S. Sastry, S. K. Kumar and T. K. Patra,
"Packing, Phase Separation, and Interface Compatibility of Polymers with Reversible Cross-Links",
Macromolecules, 2026, 59, 3354-3361.
https://doi.org/10.1021/acs.macromol.6c00138
```

Please also cite LAMMPS for the MD engine.

# Polymer Crosslinking MC/MD Workflows

This repository contains Monte Carlo (MC) and molecular dynamics (MD) workflows
for dynamic polymer crosslinking with LAMMPS. The main maintained workflows are:

- `Crosslinking/`: bulk reversible crosslink creation and breaking.
- `Thin_film_crosslink/`: thin-film reversible crosslink creation and breaking,
  with surface-tension output.
- `Bond_exchange/`: bond-exchange workflow where the number of crosslinks is
  fixed and partners are exchanged.

Each workflow alternates short LAMMPS MD blocks with a Python MC step that
updates `system.data`.

## Which Folder Should I Use?

Use `Crosslinking/` for bulk dynamic crosslinking where the crosslinking degree
can change through creation and breaking moves.

Use `Thin_film_crosslink/` for thin-film/interface simulations. It uses an NVT
LAMMPS setup, extra topology capacity, surface-tension output, and type-2/type-3
crosslink bond distinction.

Use `Bond_exchange/` when the crosslinking degree should stay fixed and only the
bond partners should change.

The older `bond_creation/` folder contains previous/generated run files and is
not the recommended starting point for new users.

## Requirements

- Python with `numpy`. On this machine, use Anaconda `python`, not
  `/usr/bin/python3`.
- LAMMPS with the `MOLECULE` package enabled, because the inputs use
  `atom_style full`.

On this machine, the working LAMMPS binary is:

```bash
/Users/rahulkarmakar/Downloads/lammps-2Aug2023/src/lmp_serial
```

The `lmp_mac` binary in the same source tree is not suitable for these inputs
because it does not include the `MOLECULE` package.

## Environment Setup

From the repository root:

```bash
source env.sh
```

This sets `LAMMPS_BIN` and adds the LAMMPS binary directory to `PATH`.

If you are using a different machine or LAMMPS build, either edit `env.sh` or
set `LAMMPS_BIN` directly:

```bash
export LAMMPS_BIN=/path/to/your/lmp_serial
```

## Quick Sanity Tests

These tests do not run a full simulation. They check Python syntax and important
workflow markers.

```bash
python Crosslinking/test_sanity.py
python Thin_film_crosslink/test_sanity.py
python Bond_exchange/test_sanity.py
```

## Running a Workflow

Example for bulk crosslinking:

```bash
cd Crosslinking
source ../env.sh
python lammps_run.py
```

The same pattern works for:

```bash
cd Thin_film_crosslink
source ../env.sh
python lammps_run.py
```

and:

```bash
cd Bond_exchange
source ../env.sh
python lammps_run.py
```

The driver scripts run LAMMPS through `jobsubmission.sh`, then run `MC.py`.
LAMMPS writes `system.data`, `traj-current.lammpstrj`, and `pairdistance.dump`;
the MC script reads those files and updates the topology.

## Crosslinking Degree

For `Crosslinking/` and `Thin_film_crosslink/`, the crosslinking degree is
controlled by reversible creation and breaking moves. The main parameter is
`mu` in `MC.py`: larger `mu` favors more crosslinks, while smaller `mu` favors
fewer crosslinks.

With the current one-crosslink-per-atom logic, a 10000-atom system can have at
most 5000 crosslink bonds. The actual number is usually lower because candidate
pairs must be within the cutoff and MC acceptance depends on the current
configuration.

For `Bond_exchange/`, the crosslinking degree is fixed by the starting topology.
Exchange moves change partners but do not change the total number of crosslink
bonds.



## Notes

- The current scripts write output files in-place. For production runs, work in
  a copied run directory or commit/checkpoint your inputs before long runs.
- `lammps_run.py` currently controls the number of MD/MC cycles through
  `Total_file_generate`.
- Full production settings are intentionally not shortened. The smoke tests used
  during code cleanup were run in temporary copies with reduced MD steps.
