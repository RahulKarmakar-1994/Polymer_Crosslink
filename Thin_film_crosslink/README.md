# Thin-film crosslinking MC/MD workflow

This folder runs reversible dynamic crosslinking for the thin-film system. The
active MC move set is bond creation and bond breaking, not bond exchange.

`mu` in `MC.py` is the dynamic-bond chemical potential. Increasing `mu`
favors crosslink creation and a higher crosslink percentage; decreasing `mu`
favors fewer crosslinks.

## Files

- `db_in.lammps`: LAMMPS input. It writes `system.data`,
  `traj-current.lammpstrj`, and `pairdistance.dump`.
- `lammps_run.py`: Driver loop. It runs LAMMPS, then runs `MC.py`.
- `MC.py`: Monte Carlo creation/breaking step.
- `initial.data`: Initial LAMMPS data file.
- `try.sh` and `jobsubmission.sh`: Shell wrappers around `lmp_serial`.

## Neighbor list source

`MC.py` now reads candidate pair distances from LAMMPS `pairdistance.dump`
using the `read_pair_distance()` function. It no longer compiles or runs
`neighbourlist.cpp`.

LAMMPS writes the pair-distance file through this line in `db_in.lammps`:

```lammps
dump distance all local 1000 pairdistance.dump index c_1[1] c_1[2] c_2[1]
```

Existing crosslink bonds are added back into the MC neighbor list after reading
`pairdistance.dump`, because bonded pairs may be excluded from LAMMPS pair/local
output by `special_bonds`.

## Important MC parameters

In `MC.py`:

- `MCstep`: number of MC attempts after each MD block.
- `Pf` and `Pr`: proposal factors used in the creation/breaking acceptance
  prefactors.
- `mu`: dynamic-bond chemical potential controlling crosslink percentage.
- `cutoff`: maximum distance used for candidate crosslink partners.

## Crosslinking degree

This system has 10000 atoms and 9500 normal polymer bonds. The current
`initial.data` contains 0 crosslink bonds, so it starts uncrosslinked.

In the current MC logic, an atom can be in at most one crosslink because
crosslinked atoms are stored in `crosslink_monomer` and are excluded from new
creation moves. Therefore the theoretical maximum is:

```text
maximum crosslink bonds = N_tot / 2 = 10000 / 2 = 5000
```

The actual value will usually be lower because candidates must be within
`cutoff` and the creation/breaking acceptance depends on `mu`.

To target a different crosslinking degree:

- Change `mu` in `MC.py`: larger `mu` favors more crosslinks; smaller `mu`
  favors fewer crosslinks.
- Change `MCstep` or total MD/MC cycles in `lammps_run.py` if the system needs
  more time to equilibrate.
- Change the starting topology in `initial.data` or `system.data` if you want a
  different initial number of crosslinks.
- Change the one-crosslink-per-atom logic in `MC.py` only if you want higher
  functionality/valency per atom.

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

The first LAMMPS call should generate the files needed by `MC.py`. Running
`MC.py` alone requires `system.data`, `traj-current.lammpstrj`, and
`pairdistance.dump` to already exist.

## Small sanity test

This test checks that the Python files compile and that the MC script is using
LAMMPS pair distances rather than `neighbourlist.cpp`:

```bash
python3 test_sanity.py
```
