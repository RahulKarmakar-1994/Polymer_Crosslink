#!/usr/bin/env python3
"""Static sanity checks for the Bond_exchange folder.

This does not run LAMMPS or execute MC.py, because MC.py expects simulation
outputs to exist. It only checks syntax and key workflow markers.
"""

from pathlib import Path
import py_compile


ROOT = Path(__file__).resolve().parent


def compile_file(name):
    py_compile.compile(str(ROOT / name), doraise=True)


def main():
    compile_file("MC.py")
    compile_file("lammps_run.py")

    mc_text = (ROOT / "MC.py").read_text(encoding="utf-8")
    lammps_text = (ROOT / "db_in.lammps").read_text(encoding="utf-8")

    assert "def Bond_exchange" in mc_text
    assert "Nb,M,exchange_step = Bond_exchange" in mc_text
    assert "delete bond" in mc_text
    assert "create bond" in mc_text
    assert "deltaU" in mc_text
    assert "pairdistance.dump" in mc_text
    assert "dump distance all local" in lammps_text

    print("Bond_exchange sanity checks passed.")


if __name__ == "__main__":
    main()
