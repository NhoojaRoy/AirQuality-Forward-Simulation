import argparse
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import animation
from matplotlib.cm import ScalarMappable
from matplotlib.axis import Axis
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib.spines import Spine
from matplotlib.widgets import Button, Slider
from matplotlib.ticker import MaxNLocator
from scipy import ndimage
from shapely import wkt

from airquality.layer2d.output import read_run
from tools.layer2d.style import apply_style


def _outline(ax, geom, color):
    polys = getattr(geom, "geoms", [geom])
    for p in polys:
        for ring in [p.exterior, *p.interiors]:
            x, y = ring.xy
            ax.plot(np.asarray(x) / 1e3, np.asarray(y) / 1e3, color=color, lw=1.2, zorder=6)


class Viewer:
    def __init__(self, run_dir, fps=None, stride=None, color_limits=None, cache_size=16, blit=True):
        apply_style()
        r = self.reader = read_run(run_dir, cache_size)
        m, cfg = r.manifest, r.manifest.get("viewer", {})
        if r.n == 0:
            raise ValueError(f"{run_dir} has no saved frames (status {r.status})")
        self.fps = fps or cfg.get("fps", 10.0)
        self.s = s = stride or cfg.get("arrow_stride", 4)
        clim = color_limits or cfg.get("color_limits") or [0.0, m.get("c_max", 1.0)]
        xc, yc = r.static("x_centers") / 1e3, r.static("y_centers") / 1e3
        xe, ye = r.static("x_edges") / 1e3, r.static("y_edges") / 1e3
        extent = [xe[0], xe[-1], ye[0], ye[-1]]
        roi, dem = r.static("roi"), r.static("dem")
        self.xe, self.ye, self.roi = xe, ye, None if roi is None else roi.astype(bool)
        self.fig = fig = plt.figure(figsize=(22, 7.8))
        gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.06], hspace=0.3, wspace=0.18, left=0.04, right=0.98, top=0.86, bottom=0.08)
        self.ax_c, self.ax_w, self.ax_p = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
        f0 = r.read_frame(0)
        alpha = np.where(roi.astype(bool), 1.0, 0.45) if cfg.get("plot_mask", "roi") == "roi" and roi is not None else None
        self.im = self.ax_c.imshow(f0["C"], origin="lower", extent=extent, cmap="inferno", norm=Normalize(*clim),
                                   interpolation="nearest", alpha=alpha, animated=True, zorder=1)
        fig.colorbar(self.im, ax=self.ax_c, label="PM$_{2.5}$ [µg/m$^3$]", shrink=0.85, extend="max")
        if dem is not None and np.isfinite(dem).any():
            self.ax_w.imshow(dem, origin="lower", extent=extent, cmap="Greys", alpha=0.35, zorder=0)
            levels = MaxNLocator(7).tick_values(np.nanmin(dem), np.nanmax(dem))
            for ax, col in ((self.ax_c, "0.85"), (self.ax_w, "0.35")):
                cs = ax.contour(xc, yc, dem, levels=levels, colors=col, linewidths=0.6, zorder=3)
                ax.clabel(cs, fontsize=7, fmt="%d m")
        geom = wkt.loads(m["region_wkt"])
        _outline(self.ax_c, geom, "white")
        _outline(self.ax_w, geom, "k")
        _outline(self.ax_p, geom, "k")
        self._exposure_pane(fig, m, extent)
        points = [src for src in m.get("sources", []) if src["kind"] == "point" and src["x"]]
        self.src_ids = [s["id"] for s in points]
        self.peaks = {k: max(d.get("sources", {}).get(k, {}).get("rate_ug_s", 0.0) for d in r.diagnostics)
                      for k in {k for d in r.diagnostics for k in d.get("sources", {})}}
        self.src_peak = np.array([self.peaks[k] for k in self.src_ids])
        xy = np.array([[src["x"][0] / 1e3, src["y"][0] / 1e3] for src in points]).reshape(-1, 2)
        self.src_marks = [ax.scatter(xy[:, 0], xy[:, 1], marker="^", s=55, facecolors="C2", edgecolors="k", linewidths=0.8,
                                     zorder=7, animated=True) for ax in (self.ax_c, self.ax_w, self.ax_p)]
        for src in points:
            self.ax_c.annotate(src["id"], (src["x"][0] / 1e3, src["y"][0] / 1e3), xytext=(4, 4), textcoords="offset points",
                               color="white", fontsize=7, zorder=8)
        smax = m.get("speed_max", 1.0) or 1.0
        snorm = Normalize(0, smax)
        self.q = self.ax_w.quiver(xc[::s], yc[::s], f0["wind_u"][::s, ::s], f0["wind_v"][::s, ::s], f0["speed"][::s, ::s],
                                  cmap="viridis", norm=snorm, scale=smax / cfg.get("arrow_length", 0.04), scale_units="width",
                                  width=cfg.get("arrow_width", 0.0025), animated=True, zorder=5)
        ref = max(1, round(smax / 2))
        self.ax_w.quiverkey(self.q, 0.86, 1.03, ref, f"{ref} m/s", labelpos="E", coordinates="axes")
        fig.colorbar(ScalarMappable(snorm, "viridis"), ax=self.ax_w, label="wind speed [m/s] (grid basis)", shrink=0.85)
        for ax, title in ((self.ax_c, "PM$_{2.5}$, layer mean 0–H"), (self.ax_w, "Prescribed wind and terrain"),
                          (self.ax_p, "Forest, population and exposure")):
            ax.set(xlim=extent[:2], ylim=extent[2:], xlabel="UTM easting [km]", ylabel="UTM northing [km]", aspect="equal", title=title)
        self.time_text = fig.text(0.04, 0.955, "", fontsize=13, animated=True)
        self.info_text = fig.text(0.04, 0.895, "", fontsize=8.5, animated=True)
        self.slider = Slider(fig.add_subplot(gs[1, 0:2]), "frame", 0, r.n - 1, valinit=0, valstep=1)
        self.slider.drawon = False
        self.button = Button(fig.add_axes([0.7, 0.02, 0.05, 0.045]), "play")
        self.slider.on_changed(lambda v: self.draw_frame(int(v)) if self.slider.eventson else None)
        self.button.on_clicked(lambda _: self.toggle())
        self.animated = [self.im, self.q, self.time_text, self.info_text, self.slider.poly, self.slider.valtext, *self.src_marks]
        self.animated += [self.boxes] if self.boxes is not None else []
        self.animated += [a for a in (getattr(self.slider, "_handle", None),) if a is not None]
        for a in self.animated:
            a.set_animated(True)
        self.overlays = sorted((a for ax in (self.ax_c, self.ax_w, self.ax_p) for a in ax.get_children()
                                if a.get_zorder() >= 3 and not a.get_animated() and not isinstance(a, (Spine, Axis))),
                               key=lambda a: a.get_zorder())
        self.blit = blit and fig.canvas.supports_blit
        self.background, self.k, self.playing = None, 0, False
        fig.canvas.mpl_connect("draw_event", self._on_draw)
        self.timer = fig.canvas.new_timer(interval=int(1000 / self.fps))
        self.timer.add_callback(lambda: self.draw_frame((self.k + 1) % r.n))
        fig.canvas.draw()
        self.draw_frame(0)

    def _exposure_pane(self, fig, m, extent):
        fp, r, ax = m.get("forest_population", {}), self.reader, self.ax_p
        forest, pop = r.static("forest"), r.static("population")
        self.thr = fp.get("concentration_threshold_ug_m3", 50.0)
        self.pop_min = fp.get("min_population_density", 100.0)
        self.pop = pop
        self.cell_km2 = (m["grid"]["h"] / 1e3) ** 2
        self.zone = max(1, round(fp.get("zone_size_km", 5.0) * 1e3 / m["grid"]["h"]))
        if fp.get("toggle_forest", True) and forest is not None:
            imf = ax.imshow(np.ma.masked_invalid(forest), origin="lower", extent=extent, cmap="Greens", norm=Normalize(0, 1),
                            interpolation="nearest", zorder=0)
            fig.colorbar(imf, ax=ax, label="forest fraction", shrink=0.85, pad=0.02)
        if fp.get("toggle_population", True) and pop is not None:
            levels = [lv for lv in (100, 300, 1000, 3000, 10000) if lv < pop.max()]
            xc, yc = r.static("x_centers") / 1e3, r.static("y_centers") / 1e3
            cs = ax.contour(xc, yc, ndimage.gaussian_filter(pop, 1.0), levels=levels,
                            colors=plt.cm.Purples(np.linspace(0.55, 1.0, len(levels))), linewidths=1.2, zorder=4)
            fig.colorbar(cs, ax=ax, label="population density contours [people/km$^2$]", shrink=0.85, pad=0.06, location="bottom",
                         aspect=40)
        self.boxes = None
        if fp.get("box_population_impact", True):
            self.boxes = PolyCollection([], facecolors="none", edgecolors="red", linewidths=1.6, zorder=8, animated=True)
            ax.add_collection(self.boxes)

    def _exposure(self, C):
        mask = C > self.thr
        if self.pop is not None:
            mask &= self.pop >= self.pop_min
        z, (ny, nx) = self.zone, mask.shape
        hit = np.zeros((-(-ny // z), -(-nx // z)), bool)
        jj, ii = np.nonzero(mask)
        hit[jj // z, ii // z] = True
        bj, bi = np.nonzero(hit)
        x0, x1 = self.xe[bi * z], self.xe[np.minimum((bi + 1) * z, nx)]
        y0, y1 = self.ye[bj * z], self.ye[np.minimum((bj + 1) * z, ny)]
        boxes = np.stack([np.stack([x0, y0], -1), np.stack([x1, y0], -1), np.stack([x1, y1], -1), np.stack([x0, y1], -1)], 1)
        n = len(bj)
        if self.pop is None:
            return boxes, f"zones with C > {self.thr:g} µg/m$^3$: {n}"
        people = self.pop * self.cell_km2
        local = f", {people[mask & self.roi].sum():,.0f} in district" if self.roi is not None else ""
        return boxes, (f"exposed (C > {self.thr:g} µg/m$^3$, density >= {self.pop_min:g} people/km$^2$): "
                       f"{people[mask].sum():,.0f} people in {n} zones{local}")

    def _on_draw(self, event):
        self.background = self.fig.canvas.copy_from_bbox(self.fig.bbox) if self.blit else None
        self._draw_animated()

    def _draw_animated(self):
        for a in sorted(self.animated + self.overlays, key=lambda a: a.get_zorder()):
            self.fig.draw_artist(a)

    def _text(self, f, exposure):
        d, g = f["diagnostics"], self.reader.manifest["grid"]
        st = d.get("stability", {})
        src = "  ".join(f"{k}: {v['rate_ug_s']:.2g} µg/s" for k, v in d.get("sources", {}).items() if v["rate_ug_s"] > 0.05 * self.peaks[k])
        H = f["H"] if "H" in f else None
        h = f" | H mean {np.nanmean(H[self.roi] if self.roi is not None else H):.0f} m" if H is not None else ""
        bnd = " ".join(f"{k[0].upper()}={v:.0f}" for k, v in d.get("boundary_inflow_C_ug_m3", {}).items())
        return (f"grid {g['nx']}x{g['ny']} @ {g['h']:g} m | since previous frame: adv {st.get('adv', 0):.2f}  dif {st.get('dif', 0):.2f}  "
                f"combined {st.get('combined', 0):.2f}  substeps {d.get('substeps', 0)} | inflow C [µg/m$^3$] {bnd}{h}\n"
                f"{exposure}\nactive sources: {src or 'none'}")

    def draw_frame(self, k, blit=None):
        f = self.reader.read_frame(k)
        if f["diagnostics"]["frame"] != k:
            raise RuntimeError(f"diagnostics row {f['diagnostics']['frame']} does not match frame {k}")
        s = self.s
        self.im.set_data(f["C"])
        self.q.set_UVC(f["wind_u"][::s, ::s], f["wind_v"][::s, ::s], f["speed"][::s, ::s])
        boxes, exposure = self._exposure(f["C"])
        if self.boxes is not None:
            self.boxes.set_verts(boxes)
        rates = np.array([f["diagnostics"].get("sources", {}).get(i, {}).get("rate_ug_s", 0.0) for i in self.src_ids])
        on = rates > 0.05 * self.src_peak
        for mk in self.src_marks:
            mk.set_facecolors(np.where(on[:, None], np.array([[0.796, 0.616, 0.024, 1.0]]), np.array([[1.0, 1.0, 1.0, 0.0]])))
        self.time_text.set_text(f"{f['time_utc']}   (t = {f['t_s'] / 3600:.2f} h, frame {k} of 0-{self.reader.n - 1})")
        self.info_text.set_text(self._text(f, exposure))
        self.slider.eventson = False
        self.slider.set_val(k)
        self.slider.eventson = True
        self.k = k
        if (self.blit if blit is None else blit) and self.background is not None:
            self.fig.canvas.restore_region(self.background)
            self._draw_animated()
            self.fig.canvas.blit(self.fig.bbox)
        else:
            self.fig.canvas.draw_idle()
        return f

    def toggle(self):
        self.playing = not self.playing
        (self.timer.start if self.playing else self.timer.stop)()
        self.button.label.set_text("pause" if self.playing else "play")
        self.fig.canvas.draw_idle()

    def export_mp4(self, path, fps=None, dpi=110):
        if not animation.writers.is_available("ffmpeg"):
            raise RuntimeError("ffmpeg is not available; interactive playback still works without it")
        for a in self.animated:
            a.set_animated(False)
        try:
            writer = animation.FFMpegWriter(fps=fps or self.fps)
            with writer.saving(self.fig, str(path), dpi):
                for k in range(self.reader.n):
                    self.draw_frame(k, blit=False)
                    writer.grab_frame()
        finally:
            for a in self.animated:
                a.set_animated(True)
            self.fig.canvas.draw()
        return path

    def benchmark(self, repeats=2):
        lat = []
        for _ in range(repeats):
            for k in range(self.reader.n):
                t0 = perf_counter()
                self.draw_frame(k)
                lat.append(perf_counter() - t0)
        lat = np.array(lat)
        return {"frames": int(lat.size), "mean_ms": 1e3 * lat.mean(), "p95_ms": 1e3 * np.percentile(lat, 95),
                "budget_ms": 1e3 / self.fps, "meets_fps": bool(np.percentile(lat, 95) <= 1 / self.fps), "blit": self.blit}


def open_viewer(run_dir, show=True, **kw):
    v = Viewer(run_dir, **kw)
    if show:
        plt.show()
    return v


def main(argv=None):
    p = argparse.ArgumentParser(description="Play back a layer-2D PM2.5 run folder.")
    p.add_argument("run_dir")
    p.add_argument("--export", help="write an MP4 instead of opening a window")
    p.add_argument("--fps", type=float)
    a = p.parse_args(argv)
    if a.export:
        print(f"wrote {open_viewer(a.run_dir, show=False, fps=a.fps).export_mp4(a.export)}")
    else:
        open_viewer(a.run_dir, fps=a.fps)


if __name__ == "__main__":
    main()
