import json
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

ink = "#132d42"
mid = "#486379"
blue = "#3f76ad"
orange = "#bf4c23"
teal = "#067970"
grid = "#dae5eb"
ghost = "#f3f7fa"
purple = "#785495"
out = Path("fig")
art = Path("fig")
art.mkdir(exist_ok=True)
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": grid,
        "xtick.color": mid,
        "ytick.color": mid,
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "axes.titleweight": "bold",
        "axes.titlepad": 9,
        "axes.labelpad": 5,
        "axes.axisbelow": True,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "figure.facecolor": "white",
        "savefig.dpi": 145,
    }
)


def save(f, path):
    f.savefig(path, dpi=147)
    plt.close(f)


def binned(x, y, width=0.008):
    b = pd.DataFrame(dict(x=x, y=y)).groupby(np.floor(x / width)).median()
    return b.x, b.y


def pair(i):
    r = pd.read_csv("pairfits.csv").query("seq==@i").iloc[0]
    f, axes = plt.subplots(2, 2, figsize=(11.3, 6.7), sharex=True)
    f.subplots_adjust(
        left=0.094, right=0.969, top=0.778, bottom=0.169, hspace=0.55, wspace=0.205
    )
    f.text(
        0.032,
        0.918,
        "TIC " + str(int(r.TIC)) + "   /   Which period predicts the eclipses?",
        fontsize=17,
        weight="bold",
    )
    f.text(
        0.032,
        0.855,
        f"Gaia DR4 {int(r.source_id)}     •     {r.ra:.7f}°, {r.dec:+.7f}°     •     Time increases from left to right. Dimmer points fall lower.",
        size=10.3,
        color=mid,
    )
    t, y, e, band, held, raw = np.load(f"phot/z{i}.npy").T
    g = pd.read_csv("visits.csv").query("seq==@i")
    data = []
    if i == 413:
        z = pd.read_csv("TIC235443083-tess.csv")
        for s, a in z.groupby("sec"):
            data.append([s, a.t.to_numpy(), a.dm.to_numpy()])
    else:
        for a in ["t", "b"]:
            p = Path(f"phot/{a}{i}.npy")
            if p.exists():
                data.append(
                    [
                        int(
                            json.loads(
                                Path(
                                    ("blindt" if a == "t" else "second") + f"/{i}.json"
                                ).read_text()
                            )["sector"]
                        ),
                        *np.load(p)[:, :2].T,
                    ]
                )
    for j, p in enumerate([r.P_Gaia, r.P_ZTF]):
        phase = lambda x: ((x - r.epoch + 2400000.5) / p + 0.16) % 1 - 0.16
        a, b = axes[:, j]
        for ax in [a, b]:
            ax.grid(axis="y", color=grid)
            ax.set_xlim(-0.16, 0.84)
            ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8])
        a.set_title(
            ("Gaia catalog   /   " if j == 0 else "Two-eclipse fit   /   ")
            + f"{p:.6f} days",
            loc="left",
            fontsize=11.4,
            color=orange if j == 0 else teal,
        )
        a.scatter(phase(t), y, s=10, color=blue, alpha=0.63, linewidth=0, label="ZTF")
        a.scatter(
            phase(g.t.values),
            g.dm,
            s=24,
            color=orange,
            edgecolors="white",
            linewidth=0.5,
            label="Gaia visits",
            marker="D",
        )
        a.set_ylim(max(0.2, max(r.depthA, r.depthB) * 1.27), -0.12)
        if j == 0:
            a.legend(fontsize=9, ncol=2, loc="lower right", frameon=False)
        if j == 0:
            a.set_ylabel("Dimming (mag)")
        for l, (s, tt, v) in enumerate(data):
            x = phase(tt)
            scale = np.quantile(v, 0.98) - np.median(v)
            yy = (v - np.median(v)) / scale
            c = [teal, blue, purple, orange][l]
            bx, by = binned(x, yy, 0.011)
            b.plot(bx, by, "o-", ms=2, lw=1.1, color=c, alpha=0.9, label=f"S{s}")
        b.set_ylim(1.75, -0.56)
        b.set_xlabel("Phase relative to eclipse A")
        b.set_title("TESS   /   sector medians in phase bins", loc="left", fontsize=10)
        if j == 0:
            b.set_ylabel("Scaled dimming")
        b.legend(
            fontsize=8,
            frameon=False,
            loc="lower center",
            ncol=4,
            handlelength=1,
            columnspacing=1.1,
        )
    f.text(
        0.032,
        0.036,
        f"The proposed period places B at phase {r.phase:.3f}. ZTF sets the epoch. The same observations appear in both columns.",
        fontsize=10,
        color=mid,
    )
    save(f, art / f"tic-{int(r.TIC)}.png")


def original():
    q = pd.read_csv("legacy.csv")
    ctrl = pd.read_csv("ps_controls.csv")
    n = pd.read_csv("neighbor_series.csv", dtype={"source_id": str})
    f, axes = plt.subplots(2, 2, figsize=(11.25, 6.6))
    f.subplots_adjust(
        left=0.10, right=0.968, bottom=0.17, top=0.78, wspace=0.23, hspace=0.66
    )
    f.text(
        0.03,
        0.92,
        "Archival checks on two candidate binaries",
        fontsize=18,
        weight="bold",
    )
    f.text(
        0.03,
        0.856,
        "Pan-STARRS exposures from 2012 and a resolved neighbor in ZTF. Positive magnitudes indicate a loss of light.",
        fontsize=10.5,
        color=mid,
    )
    for j, k in enumerate([235444164, 438485644]):
        a = axes[0, j]
        w = q[(q.tic == k) & (q.survey == "PS1") & (q.expected > 0.02)].sort_values("t")
        for l, v in enumerate(w.itertuples()):
            c = ctrl[(ctrl.tic == k) & (ctrl.imageID == int(v.id))]
            a.scatter(
                l + np.random.default_rng(475).uniform(-0.12, 0.12, len(c)),
                c.dm - v.offset,
                color=blue,
                s=12,
                alpha=0.5,
                linewidth=0,
                label="Controls" if l == 0 else None,
            )
            a.errorbar(
                l,
                v.dm,
                yerr=v.err,
                fmt="o",
                ms=7,
                color=orange,
                label="Observed" if l == 0 else None,
            )
            a.scatter(
                l + 0.11,
                v.expected,
                marker="x",
                color=teal,
                s=60,
                linewidth=2,
                label="Predicted" if l == 0 else None,
            )
        a.set_xticks(
            [0, 1],
            [
                f"Exposure {l + 1} · {int(v.controls)} stars"
                for l, v in enumerate(w.itertuples())
            ],
        )
        a.set_title(f"TIC {k}   /   " + w.utc.iloc[0][:10], loc="left", fontsize=11.5)
        a.grid(axis="y", color=grid)
        a.axhline(0, lw=0.6, color=mid)
        a.set_xlim(-0.33, 1.4)
        a.set_ylim(-0.058, 0.16 if j == 0 else 0.456)
        a.legend(
            frameon=False, fontsize=8.5, ncol=3, loc="upper left", handlelength=1.4
        )
        if j == 0:
            a.set_ylabel("Dimming (mag)")
        a = axes[1, j]
        ab = "AB"[j]
        for s, lab, c in [
            ("3355808585757710848", "TIC 438485644", teal),
            ("3355808585757709440", "Neighbor 8.39″ away", orange),
        ]:
            b = n[(n.source_id == s) & (n.label == ab) & (abs(n.u) < 2.5)]
            a.scatter(
                b.u,
                b.dm,
                color=c,
                label=lab,
                s=23,
                alpha=0.85,
                edgecolors="white",
                lw=0.35,
            )
        a.axvspan(-1, 1, color=grid, alpha=0.52, zorder=-1)
        a.axhline(0, lw=0.8, color=mid)
        a.set_xlim(-2.5, 2.5)
        a.set_ylim(0.62, -0.12)
        a.grid(axis="y", color=grid)
        a.set_xlabel("Time from center in eclipse half-widths")
        a.set_title("ZTF   /   Eclipse " + ab, loc="left", size=11.5)
        if j == 0:
            a.set_ylabel("Dimming (mag)")
        a.legend(
            frameon=False, fontsize=8.5, loc="lower left", ncol=2, handlelength=1.0
        )
    f.text(
        0.028,
        0.043,
        "Each pair of 2012 exposures covers one event. ZTF separates the two stars. The shaded area marks the fitted eclipse.",
        color=mid,
        size=10,
    )
    save(f, out / "historical-eclipses.png")


def highlights():
    """Compare the two featured stars on common axes, without binning the visits."""
    left = pd.read_csv("field/confirmed.csv").query("TIC == 438485644").iloc[0]
    right = pd.read_csv("pairfits.csv").query("TIC == 235443083").iloc[0]
    source = [
        (left.TIC, left.P, left.epoch, left.phase,
         np.load(f"field/z{left.rid}.npy", allow_pickle=False),
         pd.read_csv(f"field/v{left.rid}.csv")),
        (right.TIC, right.P_ZTF, right.epoch - 2400000.5, right.phase,
         np.load(f"phot/z{right.seq}.npy", allow_pickle=False),
         pd.read_csv("visits.csv").query("seq == @right.seq")),
    ]
    navy, light, grey = "#0e2033", "#f4f9ff", "#b3c8db"
    cyan, gold = "#5bdfd5", "#ffbd71"
    f, axes = plt.subplots(1, 2, figsize=(11.8, 4.0), facecolor=navy, sharey=True)
    f.subplots_adjust(left=0.085, right=0.964, top=0.75, bottom=0.24, wspace=0.12)
    for i, (tic, period, epoch, phase_b, z, g) in enumerate(source):
        ax = axes[i]
        ax.set_facecolor(navy)
        ax.spines[:].set_visible(False)
        ax.set(xlim=(-0.18, 0.82), ylim=(0.62, -0.105),
               xticks=[0, 0.2, 0.4, 0.6, 0.8], yticks=[0, 0.2, 0.4, 0.6])
        ax.tick_params(colors=grey, labelsize=11, pad=6)
        ax.grid(axis="y", color="#2d465d", lw=0.75)
        ax.text(0, 1.24, f"TIC {int(tic)}", transform=ax.transAxes, color=light,
                size=17, weight="bold", va="baseline")
        ax.text(0, 1.075, f"{period:.6f} days", transform=ax.transAxes,
                color=cyan, size=13, va="baseline")
        for x, label in [(0, "A"), (phase_b, "B")]:
            ax.axvline(x, color="#628299", linestyle=(0, (2, 3)), lw=1, zorder=0)
            ax.text(x + 0.031, 0.39, label, size=12, color=light, weight="bold")

        def fold(t):
            return ((t - epoch) / period + 0.18) % 1 - 0.18

        ax.scatter(fold(z[:, 0]), z[:, 1], s=21, color=cyan, alpha=0.8,
                   linewidths=0, label="ZTF")
        ax.scatter(fold(g.t), g.dm, s=30, marker="D", color=gold,
                   edgecolors=navy, linewidths=0.55, label="Gaia")
    axes[0].set_ylabel("Dimming (mag)", size=12, color=grey, labelpad=8)
    f.text(0.085, 0.055, "Orbital phase relative to eclipse A", size=12, color=grey)
    axes[1].legend(loc="lower right", bbox_to_anchor=(0.974, 0.014),
                   bbox_transform=f.transFigure, frameon=False, ncol=2,
                   labelcolor=light, markerscale=1.35, fontsize=12,
                   columnspacing=1.5, handlelength=1, handletextpad=0.45)
    save(f, out / "discoveries.png")


def render():
    for r in pd.read_csv("pairfits.csv").itertuples():
        if r.checked:
            pair(r.seq)
    original()
    highlights()


if __name__ == "__main__":
    render()
