import json
import shutil
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter

import numpy as np
import zarr

SCHEMA = "layer2d-run/1"
FRAME_FIELDS = ("C", "wind_u", "wind_v", "speed", "K", "H", "temperature", "precipitation")
UNITS = {"C": "ug/m^3", "u_face": "m/s", "v_face": "m/s", "wind_u": "m/s", "wind_v": "m/s", "speed": "m/s", "K": "m^2/s", "H": "m",
         "population": "people/km^2", "temperature": "K", "precipitation": "mm/h", "dem": "m", "forest": "1", "roi": "1", "solid": "1",
         "lon": "degrees_east", "lat": "degrees_north"}


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _json(obj):
    return json.loads(json.dumps(obj, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else str(o)))


class RunWriter:
    def __init__(self, path, grid, times_s, start_utc, batch_frames, dtype, fields, static, manifest):
        self.path, self.grid, self.times, self.batch, self.dtype = Path(path), grid, np.asarray(times_s), batch_frames, dtype
        self.fields, self.buffer, self.written, self.write_s, self.c_max, self.speed_max = fields, [], 0, 0.0, 0.0, 0.0
        if self.path.exists():
            shutil.rmtree(self.path)
        self.path.mkdir(parents=True)
        self.root = zarr.open_group(self.path / "data.zarr", mode="w")
        nt, ny, nx = self.times.size, grid.ny, grid.nx
        shapes = {"u_face": (ny, nx + 1), "v_face": (ny + 1, nx)}
        for name in ("u_face", "v_face") + tuple(fields):
            self.root.create_array(name, shape=(nt,) + shapes.get(name, (ny, nx)), chunks=(batch_frames,) + shapes.get(name, (ny, nx)),
                                   dtype=dtype, fill_value=np.nan, attributes={"units": UNITS[name]})
        self.root.create_array("times_s", data=self.times)
        coords = {"x_centers": grid.x_centers, "y_centers": grid.y_centers, "x_edges": grid.x_edges, "y_edges": grid.y_edges}
        for name, a in (coords | static).items():
            a = np.asarray(a)
            self.root.create_array(name, data=a.astype(np.uint8) if a.dtype == bool else a, attributes={"units": UNITS.get(name, "m")})
        times_utc = [str(np.datetime64(start_utc, "s") + np.timedelta64(int(round(t)), "s")) + "Z" for t in self.times]
        self.manifest = _json(manifest | {"schema": SCHEMA, "status": "running", "created_utc": _now(), "frames_expected": nt,
                                          "frames_written": 0, "times_s": self.times, "times_utc": times_utc, "batch_frames": batch_frames,
                                          "storage_dtype": dtype, "frame_fields": ["u_face", "v_face", *fields], "static_fields": list(static),
                                          "units": {k: UNITS[k] for k in ("u_face", "v_face", *fields, *static)}})
        (self.path / "diagnostics.jsonl").write_text("")
        self._save_manifest()

    def _save_manifest(self):
        tmp = self.path / "manifest.json.tmp"
        tmp.write_text(json.dumps(self.manifest, indent=1))
        tmp.replace(self.path / "manifest.json")

    def write_frame(self, k, data, diagnostics):
        if k != self.written + len(self.buffer):
            raise ValueError(f"frame {k} written out of order; expected {self.written + len(self.buffer)}")
        self.c_max = max(self.c_max, float(np.nanmax(data["C"])))
        self.speed_max = max(self.speed_max, float(np.nanmax(data["speed"])))
        self.buffer.append((k, data, diagnostics))
        if len(self.buffer) == self.batch:
            self.flush()

    def flush(self):
        if not self.buffer:
            return
        t0 = perf_counter()
        k0, k1 = self.buffer[0][0], self.buffer[-1][0] + 1
        for name in ("u_face", "v_face") + tuple(self.fields):
            self.root[name][k0:k1] = np.stack([d[name] for _, d, _ in self.buffer]).astype(self.dtype)
        with open(self.path / "diagnostics.jsonl", "a") as f:
            for k, _, diag in self.buffer:
                f.write(json.dumps(_json({"frame": k, "t_s": float(self.times[k])} | diag)) + "\n")
        self.written = k1
        self.buffer = []
        self.write_s += perf_counter() - t0
        self.manifest |= {"frames_written": self.written, "c_max": self.c_max, "speed_max": self.speed_max}
        self._save_manifest()

    def finalize(self, summary):
        self.flush()
        if self.written != self.times.size:
            return self.fail(RuntimeError(f"only {self.written} of {self.times.size} frames were written"))
        self.manifest |= _json(summary) | {"status": "completed", "finished_utc": _now(), "write_s": self.write_s}
        self._save_manifest()
        return self.manifest

    def fail(self, exc):
        try:
            self.flush()
        finally:
            self.manifest |= {"status": "failed", "error": f"{type(exc).__name__}: {exc}", "finished_utc": _now(), "write_s": self.write_s}
            self._save_manifest()
        return self.manifest


def open_run(path, grid, times_s, start_utc, batch_frames=5, dtype="float32", fields=FRAME_FIELDS, static=None, manifest=None):
    return RunWriter(path, grid, times_s, start_utc, batch_frames, dtype, tuple(fields), static or {}, manifest or {})


class RunReader:
    def __init__(self, path, cache_size=16):
        self.path = Path(path)
        if not (self.path / "manifest.json").exists():
            runs = sorted(m.parent.name for m in self.path.parent.glob("*/manifest.json"))
            raise FileNotFoundError(f"no run folder at {self.path}; available in {self.path.parent}: {runs or 'none'}")
        self.manifest = json.loads((self.path / "manifest.json").read_text())
        if self.manifest.get("schema") != SCHEMA:
            raise ValueError(f"{path} is not a {SCHEMA} run folder")
        self.root = zarr.open_group(self.path / "data.zarr", mode="r")
        self.times = np.asarray(self.root["times_s"][:])
        self.times_utc = self.manifest["times_utc"]
        self.n = self.manifest["frames_written"]
        self.fields = self.manifest["frame_fields"]
        self.diagnostics = [json.loads(line) for line in (self.path / "diagnostics.jsonl").read_text().splitlines()]
        self._cache, self.cache_size = OrderedDict(), cache_size

    @property
    def status(self):
        return self.manifest["status"]

    def static(self, name):
        return self.root[name][:] if name in self.root else None

    def read_frame(self, k):
        if not 0 <= k < self.n:
            raise IndexError(f"frame {k} not available; {self.n} of {self.manifest['frames_expected']} written (status {self.status})")
        if k in self._cache:
            self._cache.move_to_end(k)
            return self._cache[k]
        out = {name: self.root[name][k] for name in self.fields} | {"t_s": float(self.times[k]), "time_utc": self.times_utc[k],
                                                                     "diagnostics": self.diagnostics[k]}
        self._cache[k] = out
        if len(self._cache) > self.cache_size:
            self._cache.popitem(last=False)
        return out

    def series(self, name):
        return self.root[name][: self.n]


def read_run(path, cache_size=16):
    return RunReader(path, cache_size)


def read_frame(run, k):
    return (run if isinstance(run, RunReader) else read_run(run)).read_frame(k)
