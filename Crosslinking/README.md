# Crosslinking MC/MD workflow

This folder runs reversible dynamic crosslinking: MC attempts create and break
crosslink bonds, and LAMMPS relaxes the updated topology between MC cycles.
This is not a bond-exchange move.

## Files

- `db_in.lammps`: LAMMPS input. It writes `system.data`,
  `traj-current.lammpstrj`, and `pairdistance.dump`.
- `lammps_run.py`: Driver loop. It runs LAMMPS, then runs `MC.py`.
- `MC.py`: Monte Carlo creation/breaking step.
- `initial.data`: Initial LAMMPS data file.
- `try.sh` and `jobsubmission.sh`: Shell wrappers around `lmp_serial`.

## Important MC parameters

In `MC.py`:

- `MCstep`: number of MC attempts after each MD block.
- `Pf` and `Pr`: proposal factors used in the creation/breaking acceptance
  prefactors.
- `mu`: dynamic-bond chemical potential. Larger `mu` favors more crosslinks;
  smaller `mu` favors fewer crosslinks.
- `cutoff`: maximum distance used for candidate crosslink partners.

## Crosslinking degree

This system has 10000 atoms and 9500 normal polymer bonds. The current
`initial.data` contains 900 crosslink bonds, so it starts from about:

```text
crosslink fraction = 2 * 900 / 10000 = 0.18
```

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
- Change the starting topology in `initial.data` if you want a different
  initial number of crosslinks.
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

The first LAMMPS call reads `initial.data`. Later cycles read `system.data`
written by the previous cycle. Running `MC.py` by itself requires
`system.data`, `traj-current.lammpstrj`, and `pairdistance.dump` to already
exist.

## Small sanity test

This test checks that the Python files compile and that the MC script still has
the expected creation/breaking workflow markers:

```bash
python3 test_sanity.py
```
