"""Compare Darcy fluxes with a separate SuperLU solve and decimal residuals."""

from decimal import Decimal as D, getcontext
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

if len(sys.argv) != 2:
    raise SystemExit("Usage: python3 scripts/check_umfpack_flux.py <directory>")

getcontext().prec = 60
for case in ("A", "B"):
    lines = (Path(sys.argv[1]) / f"{case}.txt").read_text().splitlines()
    ptr, row = (np.array(line.split(), dtype=np.int64) - 1 for line in lines[:2])
    val, b, raw, final = (np.array(line.split(), dtype=float) for line in lines[2:])
    n = len(b)
    if not (n == len(raw) == len(final) == 6 * 34**2):
        raise ValueError(f"Expected 6 fields on the 34 by 34 array in case {case}")
    if not all(np.isfinite(v).all() for v in (val, b, raw, final)):
        raise ValueError(f"Nonfinite matrix, right side or solution in case {case}")
    matrix = csc_matrix((val.copy(), row, ptr), shape=(n, n))
    matrix.check_format(full_check=True)
    if not matrix.has_canonical_format or matrix.nnz != len(val):
        raise ValueError(f"Invalid sparse columns in case {case}")
    scale = abs(matrix).max(axis=1).toarray().ravel()
    if not np.all(scale > 0):
        raise ValueError(f"Empty or zero row in case {case}")
    matrix.data /= scale[row]
    lu = splu(matrix, permc_spec="COLAMD", options={"Equil": False})
    terms = [
        (row[p], j, D.from_float(val[p]))
        for j in range(n)
        for p in range(ptr[j], ptr[j + 1])
    ]
    rhs = list(map(D.from_float, b))
    x = [D(0)] * n
    residual = rhs.copy()
    for _ in range(12):
        dx = list(map(D.from_float, lu.solve(np.array(residual, dtype=float) / scale)))
        x = [u + v for u, v in zip(x, dx, strict=True)]
        residual = rhs.copy()
        weights = list(map(abs, rhs))
        for i, j, a in terms:
            z = a * x[j]
            residual[i] -= z
            weights[i] += abs(z)
        defect = max(
            abs(r) / w if w else abs(r) for r, w in zip(residual, weights, strict=True)
        )
        step = max(
            max(map(abs, dx[k::6])) / max(max(map(abs, x[k::6])), D("1e-300"))
            for k in range(6)
        )
        if max(step, defect) < D("1e-35"):
            break
    if max(step, defect) >= D("1e-25"):
        raise ArithmeticError(f"Unconverged reference for case {case}")
    # Julia stores vx, vy, total pressure, qx, qy and pore pressure at each node.
    for k, field in ((3, "qx"), (4, "qy")):
        peak = max(map(abs, x[k::6]))
        if not peak:
            raise ArithmeticError(f"Zero reference peak for {field} in case {case}")
        errors = [
            max(abs(x[j] - D.from_float(u[j])) for j in range(k, n, 6)) / peak
            for u in (raw, final)
        ]
        print(case, field, *map(float, [peak, *errors, defect, step]))
