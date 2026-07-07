# Bond-exchange MC/MD workflow

This folder runs a bond-exchange workflow. The active MC move in `MC.py` keeps
the number of crosslink bonds fixed by replacing one existing crosslink with a
new one:

```text
old bond: i-j
new bond: i-k
```

The script deletes the selected old bond and appends the new bond only when the
exchange move is accepted. It does not run the reversible creation/breaking
move set used in `Crosslinking/` or `Thin_film_crosslink/`.

## Files

- `db_in.lammps`: LAMMPS input. It writes `system.data`,
  `traj-current.lammpstrj`, and `pairdistance.dump`.
- `lammps_run.py`: Driver loop. It runs LAMMPS, then runs `MC.py`.
- `MC.py`: Monte Carlo bond-exchange step.
- `initial.data`: Initial LAMMPS data file, if you want to prepare a fresh
  `system.data`.
- `try.sh` and `jobsubmission.sh`: Shell wrappers around `lmp_serial`.

## Neighbor list source

`MC.py` reads candidate pair distances from LAMMPS `pairdistance.dump` using
`read_pair_distance()`. LAMMPS writes that file through:

```lammps
dump distance all local 1000 pairdistance.dump index c_1[1] c_1[2] c_2[1]
```

Existing crosslink bonds are added back into the MC neighbor list after reading
`pairdistance.dump`, because bonded pairs may be excluded from LAMMPS pair/local
output by `special_bonds`.

## Important MC parameters

In `MC.py`:

- `MCstep`: number of attempted exchange moves after each MD block.
- `cutoff`: maximum distance used for exchange candidates.
- `T`, `K`, `Rc`, `sigma`, `eps`: parameters used in the FENE/LJ energy change.
- `mu`: currently defined in the file, but the active bond-exchange acceptance
  uses `deltaU` and does not use `mu`. This is expected for the present
  exchange-only implementation because the crosslink count is fixed.

## Crosslinking degree

This folder does bond exchange only. The number of crosslink bonds is fixed by
the starting topology; exchange moves change partners, not the total
crosslinking degree.

The current `initial.data` has 10000 atoms, 9500 normal polymer bonds, and 500
crosslink bonds:

```text
crosslink fraction = 2 * 500 / 10000 = 0.10
```

To use a different crosslinking degree in this folder, change the starting
`system.data` or `initial.data` to contain the desired number of crosslink
bonds before running the exchange simulation. Changing `mu` will not change the
crosslink count in the current exchange-only code.

## How to run

Requirements:

- A LAMMPS executable available through `LAMMPS_BIN` or as `lmp_serial` on
  `PATH`. On this machine, from the repository root run `source env.sh`.
- A Python environment with `numpy` installed. On this machine, use `python`
  from Anaconda rather than `/usr/bin/python3`.

From this folder:

```bash
source ../env.sh
chmod +x try.sh jobsubmission.sh
python lammps_run.py
```

Important: `db_in.lammps` currently reads `system.data`. If you are starting
from `initial.data`, first prepare the starting topology as `system.data`, for
example:

```bash
cp initial.data system.data
```

Running `MC.py` by itself requires `system.data`, `traj-current.lammpstrj`, and
`pairdistance.dump` to already exist from a previous LAMMPS step.

## Small sanity test

This test checks that the Python files compile and that the folder still has
the expected exchange-workflow markers:

```bash
python3 test_sanity.py
```
