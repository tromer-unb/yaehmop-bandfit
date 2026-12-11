#!/usr/bin/env python3
"""Rewrite the WanTiBEXOS exports of existing fitting folders in the Cartesian frame of the YAeHMOP run.

Fits made before commit c4a7fa0 wrote the lattice, R and the basis positions in the frame of the
POSCAR, while bind orients its p, d orbitals in the frame rebuilt from lengths and angles (bands do not
change, optics and the position matrix do). For every folder given (or found under a root) this reruns
export_matrices with the saved parameters_huckel.dat, K, radius and the k nodes of hamiltonian_overlap_k.dat,
and replaces huckel-NP.dat, basis_set-NP, huckel-NP_r.dat, hamiltonian_overlap_k.dat, yaehmop_matrices.bind
and POSCAR. The Fermi level / midgap is read back from hamiltonian_overlap_k.dat (6 decimals).

  python scripts/reexport_frame.py validation          # every folder with a huckel-NP.dat(.gz) below it
  python scripts/reexport_frame.py DIR [DIR ...] [--jobs 12]
"""
import argparse, gzip, json, shutil, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "parameter_fitter"), str(ROOT / "source"), str(ROOT / "USER_WORKFLOW")]
import numpy as np

FILES = ("huckel-NP.dat", "basis_set-NP", "huckel-NP_r.dat", "hamiltonian_overlap_k.dat", "yaehmop_matrices.bind", "POSCAR")


def one(d):
    import bands_fit as bf
    d = Path(d)
    sm = json.loads((d / "fit_summary.json").read_text())
    lines = (d / "hamiltonian_overlap_k.dat").read_text().splitlines()
    mid = float(lines[2]); nk = int(lines[8])
    ks = np.array([[float(v) for v in l.split()[:3]] for l in lines[10:] if l.strip()])
    nodes = ks[::len(ks) // nk]
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        info = bf.export_matrices(d / "POSCAR", "vasp", d / "parameters_huckel.dat", sm["K_EHT"], nodes,
                                  sm["periodic_dim"], sm["overlap_radius"], t, list(range(len(nodes))), mid)
        from ase.io import write as ase_write
        from structure_io import read_structure
        from yaehmop_generic import contiguous_along_vacuum, yaehmop_frame
        ase_write(t / "POSCAR", yaehmop_frame(contiguous_along_vacuum(read_structure(d / "POSCAR", "vasp"),
                  sm["periodic_dim"])), format="vasp", direct=True)
        for f in FILES:
            if (t / f).exists():
                shutil.copy(t / f, d / f)
    old = sm.get("tight_binding_files", {})
    new = dict(old, max_error_rebuilt_Hk_eV=info["max_error_rebuilt_Hk_eV"], max_error_rebuilt_Sk=info["max_error_rebuilt_Sk"],
               position_matrix=info["position_matrix"], n_cells=info["n_cells"])
    new["files"] = [f for f in old.get("files", []) if f != "huckel-NP_r.dat"] + (["huckel-NP_r.dat"] if info["position_matrix"] else [])
    sm["tight_binding_files"] = new
    (d / "fit_summary.json").write_text(json.dumps(sm, indent=2) + "\n")
    gz = (d / "huckel-NP.dat.gz").exists()
    for f in ("huckel-NP.dat", "huckel-NP_r.dat"):      # large files (> 10 MB) are stored compressed
        if (d / f).exists() and (gz or (d / f).stat().st_size > 10e6):
            with open(d / f, "rb") as a, gzip.open(d / (f + ".gz"), "wb") as b:
                shutil.copyfileobj(a, b)
            (d / f).unlink()
    return str(d), info["position_matrix"] and info["position_matrix"]["max_S_quadrature_minus_S_eht"]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dirs", nargs="+", type=Path); ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    dirs = sorted({p.parent for r in a.dirs for n in ("huckel-NP.dat", "huckel-NP.dat.gz") for p in ([r / n] if (r / n).exists() else r.rglob(n))})
    with ProcessPoolExecutor(a.jobs) as ex:
        for d, e in ex.map(one, dirs):
            print(f"{d}: max|S_quad - S_EHT| = {e}", flush=True)
