import hashlib
import json
from pathlib import Path

import numpy as np


def file_identity(path):
    p = Path(path).resolve()
    st = p.stat()
    return {"path": str(p), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def grid_identity(grid):
    return {"x0": grid.x0, "y0": grid.y0, "h": grid.h, "nx": grid.nx, "ny": grid.ny, "crs": grid.crs}


def cached(cache_dir, kind, key, compute):
    if cache_dir is None:
        return compute()
    digest = hashlib.sha256(json.dumps(key, sort_keys=True, default=str).encode()).hexdigest()[:24]
    f = Path(cache_dir) / f"{kind}_{digest}.npz"
    if f.exists():
        with np.load(f, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    out = compute()
    f.parent.mkdir(parents=True, exist_ok=True)
    np.savez(f, **out)
    return out
