"""Tier-1 backend: drive the xtb CLI (GFN2-xTB = level L0) and parse output.

Each call runs in its own temp directory so xtb's fixed-name output files
(`charges`, `wbo`, `xtbopt.xyz`) never collide.
"""
from __future__ import annotations

import os
import re
import subprocess
import tempfile
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

_ENERGY_RE = re.compile(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh")
HARTREE_TO_KCAL = 627.509474


@dataclass
class XtbResult:
    energy: float                         # Hartree
    charges: np.ndarray                   # per-atom partial charge
    wbo: dict[tuple[int, int], float]     # 0-based atom pair -> bond order
    coords: np.ndarray                    # (N,3) Angstrom (optimized if opt=True)
    symbols: list[str]


def mol_to_xyz_arrays(mol: Chem.Mol) -> tuple[list[str], np.ndarray]:
    conf = mol.GetConformer()
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    return syms, xyz


def _write_xyz(path: str, symbols: list[str], coords: np.ndarray) -> None:
    lines = [str(len(symbols)), ""]
    for s, (x, y, z) in zip(symbols, coords):
        lines.append(f"{s} {x:.10f} {y:.10f} {z:.10f}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def _read_xyz(path: str) -> tuple[list[str], np.ndarray]:
    with open(path) as fh:
        lines = fh.read().splitlines()
    n = int(lines[0])
    syms, xyz = [], []
    for ln in lines[2:2 + n]:
        parts = ln.split()
        syms.append(parts[0])
        xyz.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return syms, np.array(xyz)


def _parse_wbo(path: str) -> dict[tuple[int, int], float]:
    out: dict[tuple[int, int], float] = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for ln in fh:
            parts = ln.split()
            if len(parts) >= 3:
                i, j = int(parts[0]) - 1, int(parts[1]) - 1
                out[tuple(sorted((i, j)))] = float(parts[2])
    return out


def _parse_charges(path: str, n: int) -> np.ndarray:
    if not os.path.exists(path):
        return np.zeros(n)
    with open(path) as fh:
        vals = [float(x) for x in fh.read().split()]
    return np.array(vals[:n])


def run_xtb(symbols: list[str], coords: np.ndarray, charge: int = 0,
            uhf: int = 0, opt: bool = False, gfn: int = 2,
            threads: int = 4) -> XtbResult:
    n = len(symbols)
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(threads)
    env["MKL_NUM_THREADS"] = str(threads)
    env["OMP_STACKSIZE"] = "1G"

    with tempfile.TemporaryDirectory(prefix="xtb_") as tmp:
        inp = os.path.join(tmp, "input.xyz")
        _write_xyz(inp, symbols, coords)
        cmd = ["xtb", "input.xyz", "--gfn", str(gfn),
               "--chrg", str(charge), "--uhf", str(uhf), "--wbo"]
        if opt:
            cmd.append("--opt")
        proc = subprocess.run(cmd, cwd=tmp, env=env, capture_output=True,
                              text=True,
                              timeout=int(os.environ.get("XTB_CALL_TIMEOUT", "600")))
        if proc.returncode != 0:
            raise RuntimeError(f"xtb failed (chrg={charge}):\n{proc.stdout[-2000:]}\n{proc.stderr[-1000:]}")

        m = list(_ENERGY_RE.finditer(proc.stdout))
        if not m:
            raise RuntimeError(f"could not parse xtb energy:\n{proc.stdout[-2000:]}")
        energy = float(m[-1].group(1))

        out_coords = coords
        out_syms = symbols
        if opt and os.path.exists(os.path.join(tmp, "xtbopt.xyz")):
            out_syms, out_coords = _read_xyz(os.path.join(tmp, "xtbopt.xyz"))

        return XtbResult(
            energy=energy,
            charges=_parse_charges(os.path.join(tmp, "charges"), n),
            wbo=_parse_wbo(os.path.join(tmp, "wbo")),
            coords=out_coords, symbols=out_syms,
        )
