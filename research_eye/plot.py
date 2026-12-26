"""Figure from results/examples.npz: the 3 most intense test overpasses with radar coverage (not chosen by skill)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
z = np.load(f"{HERE}/results/examples.npz")
H = [1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 15]
cols = [("truth", "GPM radar (truth)"), ("ir", "IR only"), ("irmw", "IR + microwave"), ("gprof", "NASA GPROF (1-4 km)")]
ext = [-144, 144, -144, 144]
fig, ax = plt.subplots(6, 4, figsize=(11, 14), constrained_layout=True, gridspec_kw={"height_ratios": [1, .5] * 3})
for e in range(3):
    mask = z["mask"][e]
    for c, (k, title) in enumerate(cols):
        a = np.expm1(z[k][e].astype(float))
        a[:, ~mask] = np.nan
        if k == "gprof":
            a[4:] = np.nan
        top, sec = ax[2 * e, c], ax[2 * e + 1, c]
        top.imshow(a[2], origin="lower", extent=ext, vmin=0, vmax=3, cmap="turbo")
        top.set_facecolor("#ddd")
        top.set_title(f"{title}\n{str(z['name'][e]).split('_')[2]}  3 km" if c == 0 else title, fontsize=9)
        # west-east section through the storm centre, on the true heights
        s = a[:, 23:25].mean(1)
        sec.pcolormesh(np.arange(48) * 6 - 141, H, s, vmin=0, vmax=3, cmap="turbo", shading="nearest")
        sec.set_facecolor("#ddd")
        sec.set_ylim(1, 15)
        if c == 0:
            top.set_ylabel("y (km, north; southern-hemisphere storms mirrored)", fontsize=7)
            sec.set_ylabel("height (km)")
fig.colorbar(plt.cm.ScalarMappable(matplotlib.colors.Normalize(0, 3), "turbo"), ax=ax, shrink=.4,
             label="precipitation water content (g m$^{-3}$)")
fig.savefig(f"{HERE}/results/eyewall_examples.png", dpi=90)
