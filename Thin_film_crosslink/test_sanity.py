#!/usr/bin/env python3
"""Static sanity checks for the Thin_film_crosslink folder.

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

    assert "def Bond_creation" in mc_text
    assert "def Bond_breaking" in mc_text
    assert "mu = 19.0" in mc_text
    assert "def read_pair_distance" in mc_text
    assert "pairdistance.dump" in mc_text
    assert "subprocess.run(['g++'" not in mc_text
    assert "dump distance all local" in lammps_text

    print("Thin_film_crosslink sanity checks passed.")


if __name__ == "__main__":
    main()
