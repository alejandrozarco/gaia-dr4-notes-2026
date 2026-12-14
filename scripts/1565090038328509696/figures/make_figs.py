"""Figures for the Alcor companion candidate (Gaia DR4 1565090038328509696). Run with -I from any directory.
Inputs are the working files under work/ (data/, review/). Output: work/figs/*.png"""
import sys, os, csv, math, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from astropy.io import fits
from astropy.wcs import WCS

T = sys.argv[1]  # .../work
OUT = os.path.join(T, "figs")
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})

# --- target and Alcor (Gaia DR4 rows) ---
rows = {r["source_id"]: r for r in csv.DictReader(open(f"{T}/data/dr4_target_alcor.csv"))}
tg, al = rows["1565090038328509696"], rows["1565090003967879424"]
tra, tde = float(tg["ra"]), float(tg["dec"]); tpmra, tpmde = float(tg["pmra"]), float(tg["pmdec"])
ara, ade = float(al["ra"]), float(al["dec"])
plx = float(tg["parallax"]) - float(tg["tentative_parallax_bias"])
plxA = float(al["parallax"])  # Alcor's DR4 parallax, as used for the speeds in relative_motion.csv (changed 2026-12-14)
cosd = math.cos(math.radians(tde))

fig, axs = plt.subplots(2, 2, figsize=(12, 9.6))
fig.subplots_adjust(hspace=0.36, wspace=0.26, left=0.07, right=0.98, top=0.93, bottom=0.07)
fig.suptitle("Gaia DR4 1565090038328509696 and Alcor: data used in the note", color=INK, fontsize=13, x=0.07, ha="left")

# (a) motion from ground surveys vs Gaia's proper motion
ax = axs[0, 0]
ps = list(csv.DictReader(open(f"{T}/data/ps1_det_offsets_plxcorr.csv")))
py = np.array([float(r["jyear"]) for r in ps]); pra = np.array([float(r["dra_mas_plxcorr"]) for r in ps])
pde = np.array([float(r["ddec_mas_plxcorr"]) for r in ps])
uy, ura, ude = [], [], []
for line in open(f"{T}/data/wsa/uhsdr3_det.csv"):
    if line.startswith("#") or not line.strip(): continue
    f = [x.strip() for x in line.split(",")]
    uy.append(2017.5 + (float(f[11]) - 57936.375) / 365.25)  # MJD 57936.375 = J2017.5
    ura.append((float(f[3]) - tra) * cosd * 3.6e6); ude.append((float(f[4]) - tde) * 3.6e6)
yy = np.linspace(2009.5, 2024, 50)
ax.plot(yy, tpmra * (yy - 2017.5), color=BLUE, lw=2, label="Gaia DR4 proper motion, RA")
ax.plot(yy, tpmde * (yy - 2017.5), color=ORANGE, lw=2, label="Gaia DR4 proper motion, Dec")
ax.scatter(py, pra, s=22, color=BLUE, alpha=0.55, edgecolor="white", lw=0.6, label="Pan-STARRS1 detections (RA, Dec)")
ax.scatter(py, pde, s=22, color=ORANGE, alpha=0.55, edgecolor="white", lw=0.6)
ax.scatter(uy, ura, s=70, marker="D", color=BLUE, edgecolor="white", lw=1.2, zorder=5, label="UKIRT UHS (J, K, H)")
ax.scatter(uy, ude, s=70, marker="D", color=ORANGE, edgecolor="white", lw=1.2, zorder=5)
ax.set_xlabel("Year"); ax.set_ylabel("Offset from the Gaia 2017.5 position (mas)")
ax.set_title("(a) Ground-survey positions and the Gaia DR4 motion", loc="left", color=INK)
ax.legend(fontsize=8.5, loc="upper left")
ax.text(0.99, 0.03, "RA offsets in blue, Dec in orange\nPS1 offsets parallax-corrected; UHS not (< 40 mas)",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color=INK2)

# (b) proper-motion diagram with escape-speed circle
ax = axs[0, 1]
rm = list(csv.DictReader(open(f"{T}/review/relative_motion.csv")))
vesc = (2.12, 2.29)
for v, ls in zip(vesc, ["--", "-"]):
    r = v * plxA / 4.74047
    ax.add_patch(Circle((tpmra, tpmde), r, fill=False, ls=ls, lw=1.2, color=INK2))
ax.text(tpmra, tpmde + vesc[1] * plxA / 4.74047 - 6.0, "escape speed at 808 au projected\n(circles: 2.1 and 2.3 km/s)",
        ha="center", va="top", fontsize=8.5, color=INK2)
ax.errorbar(tpmra, tpmde, xerr=float(tg["pmra_error"]), yerr=float(tg["pmdec_error"]), fmt="*", ms=16,
            color=BLUE, mec="white", mew=1, zorder=6, label="candidate (DR4)")
lab = {0: "Alcor DR4", 1: "Alcor EDR3", 2: "Alcor Hip-Gaia mean", 3: "Alcor Hipparcos 1991"}
for i, r in enumerate(rm):
    x, y = tpmra - float(r["dpmra"]), tpmde - float(r["dpmdec"])
    ax.plot(x, y, "o", ms=9, color=ORANGE, mec="white", mew=1.2, zorder=5, label="Alcor, four references" if i == 0 else None)
    off = {0: (8, -22), 1: (-92, 2)}.get(i, (8, -4))
    ax.annotate(f"{lab[i]}\n{float(r['dvtan_kms']):.1f} km/s", (x, y), xytext=off, textcoords="offset points",
                fontsize=8.5, color=INK)
ax.set_xlim(tpmra - 26, tpmra + 26); ax.set_ylim(tpmde - 34, tpmde + 18); ax.set_aspect("equal")
ax.set_xlabel("pmRA (mas/yr)"); ax.set_ylabel("pmDec (mas/yr)")
ax.set_title("(b) Proper motions and the escape speed", loc="left", color=INK)
ax.legend(fontsize=8.5, loc="lower right")

# (c) colour-magnitude diagram against the 20-pc census (Kirkpatrick et al. 2021)
ax = axs[1, 0]
k = list(csv.DictReader(open(f"{T}/review/k21_used.csv")))
def f_(s):
    try: return float(s)
    except Exception: return np.nan
groups = {"M": ([], []), "L": ([], []), "T/Y": ([], [])}  # K21 scale: L0 = 0, T0 = 10
for r in k:
    j, kk, p, st = f_(r["JMKO"]), f_(r["KMKO"]), f_(r["plx"]), f_(r["SpAd"])
    if not (np.isfinite(j) and np.isfinite(kk) and np.isfinite(p) and np.isfinite(st)) or p <= 0: continue
    mj = j + 5 * math.log10(p / 100.0)
    g = "M" if st < 0 else ("L" if st < 10 else "T/Y")
    groups[g][0].append(j - kk); groups[g][1].append(mj)
cols = {"M": "#b8b8b8", "L": AQUA, "T/Y": ORANGE}
for g, (x, y) in groups.items():
    ax.scatter(x, y, s=12, color=cols[g], alpha=0.75, lw=0, label=f"20-pc census, late-{g} dwarfs ({len(x)})" if g == "M" else f"20-pc census, {g} dwarfs ({len(x)})")
jt, ht, kt = 14.033, 13.380, 12.733
mjt = jt + 5 * math.log10(plx / 100.0)
ax.errorbar(jt - kt, mjt, xerr=0.11, yerr=0.10, fmt="*", ms=18, color=BLUE, mec="white", mew=1, zorder=6,
            label="candidate (UHS, DR4 parallax)")
ax.annotate("candidate\nJ-K 1.30, M_J 12.08", (jt - kt, mjt), xytext=(18, 14), textcoords="offset points",
            fontsize=9, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
ax.invert_yaxis(); ax.set_xlim(-1.2, 2.8); ax.set_ylim(19, 8)
ax.set_xlabel("J - K (MKO)"); ax.set_ylabel("Absolute J (MKO)")
ax.set_title("(c) Colour and absolute magnitude, with the 20-pc census", loc="left", color=INK)
ax.legend(fontsize=8.5, loc="lower left")

# (d) luminosity vs age, Baraffe et al. 2015 tracks
ax = axs[1, 1]
txt = open(f"{T}/review/dl/bhac15/BHAC15_iso.ukidss").read()
tracks = {}
for blk in re.split(r"!\s+t \(Gyr\) =", txt)[1:]:
    age = float(blk.split()[0])
    for line in blk.splitlines():
        p = line.split()
        if len(p) >= 9 and not line.startswith("!"):
            try: m, lL = float(p[0]), float(p[2])
            except ValueError: continue
            tracks.setdefault(m, []).append((age, lL))
ax.add_patch(Rectangle((0.30, -3.83), 0.20, 0.20, color=BLUE, alpha=0.10, lw=0, label="300-500 Myr"))
ax.add_patch(Rectangle((0.391, -3.83), 0.046, 0.20, color=BLUE, alpha=0.35, lw=0, label="Ursa Major age 414 +- 23 Myr"))
for m in [0.04, 0.05, 0.06, 0.07, 0.075, 0.08, 0.09]:
    if m not in tracks: continue
    a = np.array(sorted(tracks[m])); sel = (a[:, 0] >= 0.1) & (a[:, 0] <= 3)
    star = m >= 0.075
    ax.plot(a[sel, 0], a[sel, 1], color=INK if star else INK2, lw=1.6 if m == 0.075 else 1.0,
            ls="-" if star else "--")
    xe, ye = a[sel, 0][-1], a[sel, 1][-1]
    ax.text(xe * 1.04, ye, f"{m:.3f}".rstrip("0"), fontsize=8, color=INK if star else INK2, va="center")
ax.set_xscale("log"); ax.set_xlim(0.1, 3.4); ax.set_ylim(-4.6, -2.6)
ax.set_xticks([0.1, 0.2, 0.3, 0.5, 1, 2]); ax.set_xticklabels(["0.1", "0.2", "0.3", "0.5", "1", "2"])
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())  # newer matplotlib labels minor log ticks
ax.set_xlabel("Age (Gyr)"); ax.set_ylabel("log L / Lsun")
ax.set_title("(d) Luminosity and age, with model tracks", loc="left", color=INK)
ax.text(0.115, -3.70, "candidate\nlog L -3.73 +- 0.10", fontsize=9, color=BLUE, va="center")
ax.legend(fontsize=8.5, loc="lower left")
ax.text(0.99, 0.97, "Baraffe et al. 2015 tracks, labelled in Msun:\nsolid: 0.075 Msun and above, dashed: below",
        transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK2)
fig.savefig(f"{OUT}/alcor_bd_evidence.png", dpi=150)

# --- image figure: UHS K wide view and J/H/K zooms ---
def load(fn):
    h = fits.open(fn); hdu = next(x for x in h if x.data is not None and x.data.ndim == 2)
    return hdu.data.astype(float), WCS(hdu.header)
def stretch(d):
    med = np.nanmedian(d); mad = np.nanmedian(np.abs(d - med)) * 1.4826
    return np.arcsinh((d - med) / (2 * mad))
fig = plt.figure(figsize=(12, 6.2))
fig.suptitle("UKIRT Hemisphere Survey images (north up, east left)", color=INK, fontsize=13, x=0.02, ha="left")
d, w = load(f"{T}/review/dl/img/uhs_K.fits")
ax = fig.add_axes([0.07, 0.08, 0.50, 0.78], projection=w)
ax.imshow(stretch(d), origin="lower", cmap="gray_r", vmin=-2, vmax=12)
ax.grid(False)
if w.pixel_to_world_values(0, 0)[1] > w.pixel_to_world_values(0, 50)[1]: ax.invert_yaxis()  # north up
for lon, lat, lbl, c in [(ara, ade, "Alcor (G = 4.0)", ORANGE), (tra, tde, "candidate (K = 12.7)", BLUE)]:
    x, y = w.world_to_pixel_values(lon, lat)
    ax.add_patch(Circle((x, y), 6, fill=False, color=c, lw=1.6))
    ax.text(x + 9, y + 5, lbl, color=c, fontsize=10, fontweight="bold")
x0, y0 = w.world_to_pixel_values(tra, tde)
scale = abs(w.proj_plane_pixel_scales()[0].to_value("arcsec"))
L = 1000 / scale / 100  # arrow length: motion in 100 yr scaled to pixels? -> use 10" per 100 yr marker
x1, y1 = w.world_to_pixel_values(tra + tpmra * 100 / 3.6e6 / cosd, tde + tpmde * 100 / 3.6e6)
ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
            arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.6))
ax.text(0.02, 0.03, f"UHS K 2019.45; arrow = candidate's motion in 100 yr (11.5\");\nseparation 32.8\" = 808 au at {1000/plx:.1f} pc",
        transform=ax.transAxes, fontsize=8.5, color=INK2)
ax.coords[0].set_axislabel("RA"); ax.coords[1].set_axislabel("Dec")
ax.set_title(f"Wide view, {scale*d.shape[1]:.0f}\" across", loc="left", color=INK, fontsize=10)
for i, b in enumerate(["J", "H", "K"]):
    d, w = load(f"{T}/review/dl/img/uhs_{b}.fits")
    x, y = w.world_to_pixel_values(tra, tde); hw = 6 / scale
    ax = fig.add_axes([0.63 + i * 0.12, 0.42, 0.11, 0.30])
    cut = d[int(y - hw):int(y + hw), int(x - hw):int(x + hw)]
    flip = w.pixel_to_world_values(0, 0)[1] > w.pixel_to_world_values(0, 50)[1]
    ax.imshow(stretch(cut), origin="upper" if flip else "lower", cmap="gray_r", vmin=-2, vmax=10)
    ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
    ax.set_title(f"{b} {['2015.05','2023.37','2019.45'][i]}", color=INK, fontsize=10)
    ax.text(0.5, -0.08, "12\" box", transform=ax.transAxes, ha="center", fontsize=8, color=INK2)
fig.text(0.63, 0.24, "Zooms on the candidate: a point-like source; the dark vertical\nband to its right is Alcor's diffraction spike (about 1\" away).",
         fontsize=9, color=INK2)
fig.savefig(f"{OUT}/alcor_bd_images.png", dpi=150)
print("ok", OUT)
