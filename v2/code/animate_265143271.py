"""Animate TIC 265143271: the folded TESS light curve with a drawing of two eclipsing stars in step.

The light curve is real data. The stars are an illustration: their sizes and colours are not
measured, and only the timing of the eclipses comes from the data.

uv run --with matplotlib --with numpy python v2/code/animate_265143271.py out_dir [step]
It reads v2/light_curve_265143271.csv: the phase, the brightness in % and its error, one point a line.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager
import matplotlib.pyplot as plt
import numpy as np

P = 1.57866  # d
FRAMES = 300  # 10 s at 30 frames a second, one orbit
BG, INK, SOFT, GRID, LINE = "#0b0e14", "#f2f4f8", "#a9b2c3", "#262d3a", "#5b9df5"
R = {"a": 0.150, "b": 0.130}  # in orbit sizes; the sum gives eclipses as long as the data show
COS_I = 0.105
COLOUR = {"a": ("#fff6e0", "#f3c877"), "b": ("#ffd9a8", "#e07b39")}

pts = np.loadtxt(Path(__file__).resolve().parents[1] / "light_curve_265143271.csv", delimiter=",", skiprows=1)
out = Path(sys.argv[1])
step = int(sys.argv[2]) if len(sys.argv) > 2 else 1
out.mkdir(exist_ok=True)
phase, flux, err = pts.T
wrapped = np.concatenate([phase - 1, phase, phase + 1])
order = np.argsort(wrapped)
curve = lambda x: np.interp(x, wrapped[order], np.tile(flux, 3)[order])


def disc(inner, outer, n=360):
    """A limb-darkened disc as an RGBA picture."""
    y, x = np.mgrid[-1:1:n * 1j, -1:1:n * 1j]
    r = np.hypot(x, y)
    mu = np.sqrt(np.clip(1 - r**2, 0, 1))[..., None]
    a, b = (np.array(matplotlib.colors.to_rgb(c)) for c in (inner, outer))
    rgb = (b + (a - b) * mu) * (0.55 + 0.45 * mu)
    return np.dstack([rgb, np.clip((1 - r) * n / 2, 0, 1)])


def glow(colour, n=240):
    y, x = np.mgrid[-1:1:n * 1j, -1:1:n * 1j]
    a = 0.34 * np.clip(1 - np.hypot(x, y), 0, 1) ** 2.4
    return np.dstack([np.broadcast_to(matplotlib.colors.to_rgb(colour), (n, n, 3)), a])


STAR = {k: disc(*COLOUR[k]) for k in R}
GLOW = {k: glow(COLOUR[k][1]) for k in R}
for f in Path(__file__).parent.glob("fonts/*.ttf"):
    matplotlib.font_manager.fontManager.addfont(f)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["IBM Plex Sans", "DejaVu Sans"]})

fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor=BG)
fig.text(0.05, 0.925, "TIC 265143271", color=INK, fontsize=34, weight="bold", va="center")
fig.text(0.05, 0.872, "A possible four-star system, where two of the stars probably eclipse every 1.58 days", color=SOFT, fontsize=21, va="center")
fig.text(0.05, 0.028, "Light curve: real TESS data, sectors 66 and 67, binned.  Stars: an illustration of the eclipsing pair, sizes and colours not measured.", color=SOFT, fontsize=15, va="center")
fig.text(0.95, 0.028, "Maxim Brochin", color=SOFT, fontsize=15, va="center", ha="right")
clock = fig.text(0.95, 0.925, "", color=INK, fontsize=24, va="center", ha="right")
event = fig.text(0.95, 0.872, "", color=LINE, fontsize=21, va="center", ha="right")

sky = fig.add_axes([0.05, 0.47, 0.90, 0.37], facecolor=BG)
half = 0.33
wide = half * (0.90 * 19.2) / (0.37 * 10.8)
sky.set(xlim=(-wide, wide), ylim=(-half, half))
sky.axis("off")
t = np.linspace(0, 2 * np.pi, 400)
sky.plot(0.5 * np.sin(t), 0.5 * COS_I * np.cos(t), color=GRID, lw=1.6, zorder=0)
ims = {k: (sky.imshow(GLOW[k], extent=(0, 1, 0, 1), zorder=1), sky.imshow(STAR[k], extent=(0, 1, 0, 1), zorder=2, interpolation="bilinear")) for k in R}
sky.set(xlim=(-wide, wide), ylim=(-half, half), aspect="auto")

ax = fig.add_axes([0.09, 0.135, 0.86, 0.30], facecolor=BG)
ax.set(xlim=(-0.25 * P, 0.75 * P), ylim=(95.5, 100.5))
ax.grid(color=GRID, lw=1)
ax.set_axisbelow(True)
ax.tick_params(colors=SOFT, labelsize=16, length=0, pad=8)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("Days from the deeper eclipse", color=SOFT, fontsize=17, labelpad=8)
ax.set_ylabel("Brightness (%)", color=SOFT, fontsize=17, labelpad=12)
ax.set_yticks([96, 97, 98, 99, 100])
ax.errorbar(phase * P, flux, yerr=err, fmt="o", ms=6, color=LINE, ecolor=LINE, elinewidth=1, alpha=0.75, lw=0)
now = ax.axvline(0, color=SOFT, lw=1.4, alpha=0.6)
(dot,) = ax.plot([], [], "o", ms=17, color=INK, mec=BG, mew=2.5, zorder=5, clip_on=False)

for n in range(0, FRAMES, step):
    ph = -0.25 + n / FRAMES
    a = 2 * np.pi * ph
    # star b is in front at phase 0, where the hotter star a is covered
    front = {"b": 1, "a": -1}
    for k, s in front.items():
        x, y, z = s * 0.5 * np.sin(a), -s * 0.5 * COS_I * np.cos(a), s * np.cos(a)
        g, d = ims[k]
        r = R[k]
        d.set_extent((x - r, x + r, y - r, y + r))
        g.set_extent((x - 2.1 * r, x + 2.1 * r, y - 2.1 * r, y + 2.1 * r))
        d.set_zorder(4 if z > 0 else 2)
        g.set_zorder(1)
    sky.set(xlim=(-wide, wide), ylim=(-half, half))
    now.set_xdata([ph * P] * 2)
    dot.set_data([ph * P], [curve(ph)])
    clock.set_text(f"{(ph + 0.25) * P:.2f} of 1.58 days")
    event.set_text("Deeper eclipse" if abs(ph) < 0.042 else "Shallower eclipse" if abs(ph - 0.5) < 0.042 else "")
    fig.savefig(out / f"f{n:04d}.png", facecolor=BG)
