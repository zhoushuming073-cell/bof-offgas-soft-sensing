"""Generate all six publication-grade vector figures (PDF + EPS) and exact LaTeX tables.

Deterministic and offline: uses only exact combinatorial engines and frozen
unit-level paired moments stored in ./data. No stochastic sampling is used.

Usage:
    python3 -B generate_exhibits.py [--data ./data] [--fig-out ../figures]
                                    [--tab-out ../manuscript/tables_generated.tex]
                                    [--supp-tab-out ../supplement/supp_tables_generated.tex]
                                    [--png-dir /tmp/fig_previews]
"""

from fractions import Fraction
from math import comb, sqrt
from pathlib import Path
import argparse
import csv
import json
import statistics
import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.ticker import LogLocator, NullFormatter

from exact_arbiter import verify_archived_panels
from range_phase import minimize_K_over_c, range_thresholds
from risk_bounds import common_order_dp, zero_limit_envelopes

# Unified colorblind-safe, grayscale-distinguishable scientific palette (100% opaque for clean EPS)
NAVY = "#1B365D"
TEAL = "#00727A"
TEAL_LIGHT = "#CFEAED"
TEAL_FILL = "#E3F2F3"
TEAL_TINT = "#EEF7F8"
VERMILION = "#C84B20"
VERM_LIGHT = "#F5CBB9"
ROYAL = "#3B62A8"
ROYAL_MID = "#587AB6"
ROYAL_FILL = "#E5ECF8"
ROYAL_TINT = "#E9EFF9"
AMBER = "#C97D10"
AMBER_FILL = "#FDF3DF"
SLATE = "#526578"
LIGHT_SLATE = "#8C9CAA"
GRID = "#E3E9EE"
SPINE = "#98A8B8"
ZERO_FILL = "#F0F3F6"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "font.size": 8.8,
        "text.color": NAVY,
        "axes.edgecolor": SPINE,
        "axes.linewidth": 0.75,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": NAVY,
        "axes.labelsize": 8.8,
        "axes.titlesize": 9.3,
        "axes.titleweight": "bold",
        "axes.titlecolor": NAVY,
        "xtick.color": SLATE,
        "ytick.color": SLATE,
        "xtick.labelsize": 8.1,
        "ytick.labelsize": 8.1,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "legend.frameon": False,
        "legend.fontsize": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
    }
)


def _load_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def _save_fig(fig, fig_out: Path, stem: str, png_dir: Path | None = None):
    fig.savefig(
        fig_out / f"{stem}.pdf",
        metadata={"CreationDate": None, "ModDate": None, "Creator": "Matplotlib", "Title": stem},
    )
    fig.savefig(fig_out / f"{stem}.eps")
    if png_dir is not None:
        png_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_dir / f"{stem}.png", dpi=260)
    plt.close(fig)


def make_fig01_mechanism(fig_out: Path, png_dir: Path | None = None):
    """Fig 1: Joint rank-and-sign realizability schematic on cap-ordered units."""
    fig = plt.figure(figsize=(6.5, 2.52))
    ax = fig.add_axes([0.02, 0.03, 0.96, 0.94])
    ax.axis("off")
    ax.set_xlim(-1.65, 17.35)
    ax.set_ylim(-1.02, 3.68)

    ax.text(
        -1.45,
        3.28,
        "Same sampled positions {1, 4, 6, 8} across three cap-ordered sign sequences (table 1112, c > 0)",
        fontsize=8.0,
        weight="bold",
        color=NAVY,
        va="center",
    )

    # Column headers
    ax.text(-1.45, 2.62, "Case", fontsize=8.2, weight="bold", color=SLATE, va="center")
    for pos in range(1, 9):
        ax.text(
            pos,
            2.62,
            str(pos),
            ha="center",
            va="center",
            fontsize=8.2,
            weight="bold",
            color=VERMILION if pos == 3 else SLATE,
        )
    headers = [(9.35, r"$a$"), (10.45, r"$r(a)$"), (11.65, r"$\ell_C$"), (12.88, r"$V_{\max}$"), (15.32, "Outcome")]
    for xh, lbl in headers:
        ax.text(xh, 2.62, lbl, ha="center", va="center", fontsize=8.2, weight="bold", color=SLATE)

    ax.plot([-1.45, 17.05], [2.36, 2.36], color=GRID, lw=1.0)

    # Highlight 2nd omitted unit (position 3), cleanly bounded between horizontal rules
    ax.add_patch(
        FancyBboxPatch(
            (2.58, -0.14),
            0.84,
            2.50,
            boxstyle="square,pad=0",
            facecolor="#FFF0E9",
            edgecolor="none",
            zorder=0,
        )
    )
    ax.plot([2.58, 2.58], [-0.14, 2.36], color="#F0B89E", lw=0.9, ls="--", zorder=1)
    ax.plot([3.42, 3.42], [-0.14, 2.36], color="#F0B89E", lw=0.9, ls="--", zorder=1)

    draw = (1, 4, 6, 8)
    cases = [
        ("A", "DDDDDDDP", "Crosses U = 3", TEAL, TEAL_FILL),
        ("B", "PDDDDDDD", "No later P", SLATE, ZERO_FILL),
        ("C", "PDDDDDDP", "Capped at r = 1", SLATE, ZERO_FILL),
    ]

    for idx, (label, word, status, st_col, bg_col) in enumerate(cases):
        y = 1.88 - idx * 0.80
        adverse = sum(word[j - 1] == "D" for j in draw)
        rank = 1 + int(adverse == 3)
        ell = max(r_idx for r_idx in range(1, 5) if word[draw[r_idx - 1] - 1] == "P")
        j_eff = min(rank, ell)
        vmax = draw[j_eff - 1] - j_eff
        assert vmax == [2, 0, 0][idx]

        ax.text(-1.45, y, label, fontsize=8.8, weight="bold", color=NAVY, va="center")
        for pos, sgn in enumerate(word, 1):
            is_sampled = pos in draw
            col = TEAL if sgn == "P" else VERMILION
            marker = "o" if sgn == "P" else "s"
            sz = 215 if marker == "o" else 180
            if is_sampled:
                ax.scatter([pos], [y], s=sz, marker=marker, color=col, edgecolors=col, linewidths=1.1, zorder=3)
                txt_col = "white"
            else:
                ax.scatter([pos], [y], s=sz, marker=marker, facecolors="white", edgecolors=col, linewidths=1.15, zorder=3)
                txt_col = col
            ax.text(pos, y, sgn, ha="center", va="center", fontsize=7.9, weight="bold", color=txt_col, zorder=4)

        ax.text(9.35, y, str(adverse), ha="center", va="center", fontsize=8.4, color=NAVY)
        ax.text(10.45, y, str(rank), ha="center", va="center", fontsize=8.4, color=NAVY)
        ax.text(11.65, y, str(ell), ha="center", va="center", fontsize=8.4, color=NAVY)
        ax.text(
            12.88,
            y,
            str(vmax),
            ha="center",
            va="center",
            fontsize=8.6,
            weight="bold",
            color=TEAL if vmax > 0 else SLATE,
        )
        badge = FancyBboxPatch(
            (13.64, y - 0.23),
            3.36,
            0.46,
            boxstyle="round,pad=0.04,rounding_size=0.11",
            facecolor=bg_col,
            edgecolor="none",
            zorder=2,
        )
        ax.add_patch(badge)
        ax.text(15.32, y, status, ha="center", va="center", fontsize=7.5, weight="semibold", color=st_col, zorder=3)

    # Clean bottom legend row (all items comfortably spaced inside margins)
    ax.plot([-1.45, 17.05], [-0.18, -0.18], color=GRID, lw=0.9)
    leg_y = -0.60
    ax.scatter([-1.28], [leg_y], s=48, marker="o", color=TEAL)
    ax.text(-0.96, leg_y, "Sampled P", va="center", fontsize=7.3, color=SLATE)
    ax.scatter([1.18], [leg_y], s=44, marker="s", color=VERMILION)
    ax.text(1.50, leg_y, "Sampled D", va="center", fontsize=7.3, color=SLATE)
    ax.scatter([3.72], [leg_y], s=48, marker="o", facecolors="white", edgecolors=TEAL, lw=1.05)
    ax.scatter([4.18], [leg_y], s=44, marker="s", facecolors="white", edgecolors=VERMILION, lw=1.05)
    ax.text(4.54, leg_y, "Omitted units", va="center", fontsize=7.3, color=SLATE)
    ax.add_patch(FancyBboxPatch((7.22, leg_y - 0.14), 0.48, 0.28, boxstyle="square,pad=0", facecolor="#FFF0E9", edgecolor="#F0B89E", lw=0.8))
    ax.text(7.86, leg_y, "2nd omission (U = 3)", va="center", fontsize=7.3, color=SLATE)
    ax.text(17.05, leg_y, r"$\ell_C$: within-sample rank of last P", ha="right", va="center", fontsize=7.3, color=SLATE)

    _save_fig(fig, fig_out, "fig01_mechanism", png_dir)


def make_fig02_relaxation_price(data_dir: Path, fig_out: Path, png_dir: Path | None = None):
    """Fig 2: Theorem 3 net draw decomposition and 35-table risk-permissiveness frontier."""
    certs = _load_csv(data_dir / "certificates.csv")
    rows = [r for r in certs if r["n"] == "24" and r["metric"] == "batch" and r["tolerance"] == "positive"]
    assert len(rows) == 35 and sum(int(r["positive_batch_feasible"]) for r in rows) == 1

    j_vals = np.arange(16)
    base = comb(16, 4)
    added = np.array([8 * comb(int(j), 2) * (15 - int(j)) for j in j_vals])
    lost = np.array([comb(int(j), 4) for j in j_vals])
    net = added - lost
    assert base == 1820 and int(net.max()) == 1602 and int(j_vals[np.argmax(net)]) == 9

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.5, 2.95), gridspec_kw={"width_ratios": [1.0, 1.12]})
    fig.subplots_adjust(left=0.122, right=0.985, top=0.86, bottom=0.20, wspace=0.26)

    # Panel A
    ax1.set_title("A  First-relaxation draw decomposition", loc="left", fontsize=8.0, pad=10)
    ax1.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax1.set_axisbelow(True)
    ax1.axhline(0, color=SPINE, lw=0.9, zorder=1)
    ax1.bar(j_vals, added, width=0.72, color=TEAL_LIGHT, edgecolor=TEAL, lw=0.5, label="Added draws", zorder=2)
    ax1.bar(j_vals, -lost, width=0.72, color=VERM_LIGHT, edgecolor=VERMILION, lw=0.5, label="Lost draws", zorder=2)
    ax1.plot(j_vals, net, "-o", color=NAVY, lw=1.55, ms=3.4, mfc="white", mew=1.1, label="Net change", zorder=4)
    ax1.scatter([9], [1602], s=38, color=VERMILION, edgecolor="white", lw=0.7, zorder=5)
    ax1.annotate(
        "Peak: +1,602\n(j = 9; total 3,422)",
        xy=(8.85, 1630),
        xytext=(-0.2, 1890),
        fontsize=7.6,
        weight="semibold",
        color=VERMILION,
        va="bottom",
        arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 1.0, "connectionstyle": "arc3,rad=-0.16"},
    )
    ax1.set_xlim(-0.7, 15.7)
    ax1.set_ylim(-1550, 2500)
    ax1.set_xticks([0, 3, 6, 9, 12, 15])
    ax1.set_yticks([-1000, 0, 1000, 2000])
    ax1.set_yticklabels(["\u22121,000", "0", "1,000", "2,000"])
    ax1.set_xlabel("Suffix adverse count  j")
    ax1.set_ylabel("Change relative to rank one")
    ax1.legend(loc="lower left", handlelength=1.25, labelspacing=0.22, borderaxespad=0.25)

    # Panel B
    ax2.set_title("B  Positive nondecreasing tables (35 rules)", loc="left", fontsize=8.0, pad=10)
    ax2.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax2.set_axisbelow(True)
    ax2.axhspan(0, 20, color=TEAL_TINT, zorder=0)
    ax2.axhline(20, color=VERMILION, lw=1.2, ls="--", zorder=2)
    ax2.text(16.1, 22.3, "20% design budget", ha="right", va="bottom", color=VERMILION, fontsize=7.8, weight="semibold")
    ax2.text(16.1, 7.5, "Feasible region", ha="right", va="center", color=TEAL, fontsize=7.6, style="italic")

    highlighted_codes = {"1111", "1112", "1122", "1222", "2222"}
    bg_pts = np.array(
        [(int(r["rank_sum"]), 100.0 * int(r["numerator"]) / 10626.0) for r in rows if r["map"] not in highlighted_codes]
    )
    ax2.scatter(bg_pts[:, 0], bg_pts[:, 1], s=26, facecolors="white", edgecolors=SLATE, linewidths=1.0, zorder=3)

    highlights = [
        ("1111", TEAL, "D", (8, -9), "1111 (17.13%)"),
        ("1112", VERMILION, "D", (8, -2), "1112 (32.20%)"),
        ("1122", ROYAL, "s", (8, -4), "1122 (44.20%)"),
    ]
    for code, col, mk, offset, text_lbl in highlights:
        rec = next(r for r in rows if r["map"] == code)
        x_val = int(rec["rank_sum"])
        y_val = 100.0 * int(rec["numerator"]) / 10626.0
        ax2.scatter([x_val], [y_val], s=38, color=col, marker=mk, edgecolor="white", lw=0.6, zorder=5)
        ax2.annotate(
            text_lbl,
            xy=(x_val, y_val),
            xytext=offset,
            textcoords="offset points",
            fontsize=7.6,
            weight="bold" if code in ("1111", "1112") else "semibold",
            color=col,
        )

    # Highlight tied pair 1222 (x=7) and 2222 (x=8) at 51.38% and place label cleanly in open right space
    rec_1222 = next(r for r in rows if r["map"] == "1222")
    rec_2222 = next(r for r in rows if r["map"] == "2222")
    y_51 = 100.0 * int(rec_1222["numerator"]) / 10626.0
    ax2.scatter(
        [int(rec_1222["rank_sum"]), int(rec_2222["rank_sum"])],
        [y_51, y_51],
        s=40,
        color=NAVY,
        marker="^",
        edgecolor="white",
        lw=0.6,
        zorder=5,
    )
    ax2.annotate(
        "1222 / 2222\n(51.38%)",
        xy=(8.32, y_51),
        xytext=(10.2, 51.38),
        va="center",
        fontsize=7.6,
        weight="semibold",
        color=NAVY,
        arrowprops={"arrowstyle": "->", "color": NAVY, "lw": 0.95},
    )

    ax2.set_xlim(3.3, 16.7)
    ax2.set_ylim(0, 104)
    ax2.set_xticks([4, 6, 8, 10, 12, 14, 16])
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_yticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
    ax2.set_xlabel(r"Sum of permitted ranks  $\mathrm{\Sigma}_{a=0}^{3}\, r(a)$")
    ax2.set_ylabel("Sharp breach risk (%)")

    _save_fig(fig, fig_out, "fig02_relaxation_price", png_dir)


def make_fig03_limits_and_range(fig_out: Path, png_dir: Path | None = None):
    """Fig 3: Noncommuting zero-tolerance envelopes across d and general bounded-range phase diagram."""
    N = comb(24, 4)
    d_grid = np.arange(25)
    z_pct, l_pct, u_pct = [], [], []
    for d in d_grid:
        zd, ld = zero_limit_envelopes(24, 4, 8, (1, 1, 1, 2), int(d))
        ud, _, _ = common_order_dp(24, 4, 8, (1, 1, 1, 2), int(d), positive_tol=True)
        z_pct.append(100.0 * zd / N)
        l_pct.append(100.0 * ld / N)
        u_pct.append(100.0 * ud / N)
    z_pct, l_pct, u_pct = np.array(z_pct), np.array(l_pct), np.array(u_pct)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.0), gridspec_kw={"width_ratios": [1.0, 1.08]})
    fig.subplots_adjust(left=0.095, right=0.985, top=0.86, bottom=0.19, wspace=0.29)

    # Panel A: Z_d, L_d, U_d across d
    ax1.set_title("A   Noncommuting envelopes across d", loc="left", fontsize=8.8, pad=10)
    ax1.yaxis.grid(True, color=GRID, lw=0.7, zorder=0)
    ax1.set_axisbelow(True)
    ax1.fill_between(d_grid, l_pct, u_pct, color=ROYAL_TINT, zorder=1)
    ax1.plot(d_grid, u_pct, "-", color=ROYAL, lw=1.65, label=r"$U_d/N$: optimize, then $c\downarrow 0$", zorder=4)
    ax1.plot(d_grid, l_pct, "--", color=TEAL, lw=1.55, label=r"$L_d/N$: fix panel, then $c\downarrow 0$", zorder=3)
    ax1.plot(d_grid, z_pct, ":", color=SLATE, lw=1.5, label=r"$Z_d/N$: evaluate at $c=0$", zorder=2)

    ax1.scatter([17], [u_pct[17]], s=32, color=ROYAL, edgecolor="white", lw=0.6, zorder=5)
    ax1.scatter([18], [l_pct[18]], s=32, color=TEAL, edgecolor="white", lw=0.6, zorder=5)
    ax1.annotate(
        "32.20%\n(3,422)",
        xy=(17.2, u_pct[17] + 0.35),
        xytext=(24.1, 36.2),
        ha="right",
        va="bottom",
        fontsize=7.5,
        weight="bold",
        color=ROYAL,
        arrowprops={"arrowstyle": "->", "color": ROYAL, "lw": 0.95, "connectionstyle": "arc3,rad=0.12"},
    )
    ax1.annotate(
        "31.41% (3,338)\n(\u221284 draws)",
        xy=(17.9, l_pct[18] - 0.5),
        xytext=(14.4, 10.5),
        ha="center",
        va="center",
        fontsize=7.3,
        weight="semibold",
        color=TEAL,
        arrowprops={"arrowstyle": "->", "color": TEAL, "lw": 0.95, "connectionstyle": "arc3,rad=-0.10"},
    )
    ax1.annotate(
        "17.13% (1,820)",
        xy=(4, z_pct[4] - 0.3),
        xytext=(0.0, 8.2),
        fontsize=7.2,
        weight="semibold",
        color=SLATE,
        arrowprops={"arrowstyle": "->", "color": SLATE, "lw": 0.85},
    )
    ax1.set_xlim(-0.5, 24.5)
    ax1.set_ylim(-1.0, 45.0)
    ax1.set_xticks([0, 4, 8, 12, 16, 20, 24])
    ax1.set_yticks([0, 10, 20, 30, 40])
    ax1.set_yticklabels(["0%", "10%", "20%", "30%", "40%"])
    ax1.set_xlabel("Adverse unit count  d")
    ax1.set_ylabel("Sharp breach risk (%)")
    ax1.legend(loc="upper left", fontsize=7.2, handlelength=1.55, labelspacing=0.18, borderaxespad=0.22)

    # Panel B: General bounded-range phase diagram across c in [1e-4, 3e4]
    c_grid = np.geomspace(1e-4, 3e4, 700)
    betas, rhos, Ms, Ks = [], [], [], []
    for cv in c_grid:
        b, rh, M, K = range_thresholds(float(cv))
        betas.append(b)
        rhos.append(rh)
        Ms.append(M)
        Ks.append(K)
    betas = np.array(betas)
    Ms = np.array(Ms)
    Ks = np.array(Ks)

    ax2.set_title("B   Bounded-range phase diagram", loc="left", fontsize=8.8, pad=10)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1e-4, 3e4)
    ax2.set_ylim(1.0, 1e5)

    # Shaded phase regions on R >= 1 (100% opaque hex colors)
    y_bot = np.ones_like(c_grid)
    y_top = np.full_like(c_grid, 1e5)
    beta_clip = np.clip(betas, 1.0, 1e5)
    M_clip = np.clip(Ms, 1.0, 1e5)
    K_clip = np.clip(Ks, 1.0, 1e5)

    ax2.fill_between(c_grid, y_bot, beta_clip, color=ZERO_FILL, zorder=0)
    ax2.fill_between(c_grid, beta_clip, M_clip, color=AMBER_FILL, zorder=0)
    ax2.fill_between(c_grid, M_clip, K_clip, color=TEAL_FILL, zorder=0)
    ax2.fill_between(c_grid, K_clip, y_top, color=ROYAL_FILL, zorder=0)

    ax2.plot(c_grid, K_clip, color=NAVY, lw=1.45, zorder=3)
    ax2.plot(c_grid[Ms > 1.0], M_clip[Ms > 1.0], color=AMBER, lw=1.25, ls="--", zorder=3)
    ax2.plot(c_grid[betas > 1.0], beta_clip[betas > 1.0], color=SLATE, lw=1.2, ls=":", zorder=3)
    ax2.axhline(1.0, color=SLATE, lw=2.2, zorder=3)

    # Non-monotonic horizontal slice at R = 100 (opaque vermilion)
    ax2.axhline(100.0, color=VERMILION, lw=1.0, ls="-.", zorder=2)
    ax2.text(1.4e-4, 138.0, "R = 100 slice", fontsize=7.1, color=VERMILION, style="italic")

    # Mark c=0.01 and global minimum c*
    _, _, _, k01 = range_thresholds(0.01)
    c_star, k_star = minimize_K_over_c()
    ax2.scatter([0.01], [k01], s=28, color=VERMILION, edgecolor="white", lw=0.6, zorder=5)
    ax2.annotate(
        "c = 0.01\nK = 1,616.0",
        xy=(0.014, k01),
        xytext=(0.14, 1.65e3),
        ha="left",
        va="center",
        fontsize=7.2,
        color=VERMILION,
        weight="semibold",
        arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 0.9},
    )
    ax2.scatter([c_star], [k_star], s=30, color=NAVY, marker="D", edgecolor="white", lw=0.6, zorder=5)
    ax2.annotate(
        f"Min K = {k_star:.2f}\n(c* = {c_star:.2f})",
        xy=(c_star, k_star * 0.85),
        xytext=(0.35, 8.2),
        ha="center",
        va="top",
        fontsize=7.2,
        color=NAVY,
        weight="semibold",
        arrowprops={"arrowstyle": "->", "color": NAVY, "lw": 0.9},
    )

    # Region labels cleanly centered inside their regions
    ax2.text(0.9, 2.2e4, r"$B_0$ = 3,422", ha="center", va="center", fontsize=8.4, weight="bold", color=ROYAL)
    ax2.text(2.2e-3, 14.0, r"$B_1$ = 3,338", ha="center", va="center", fontsize=8.2, weight="bold", color=TEAL)
    ax2.text(6.8e3, 3.2, "0", ha="center", va="center", fontsize=8.4, weight="bold", color=SLATE)
    b_t, _, M_t, _ = range_thresholds(320.0)
    ax2.annotate(
        r"$T$ = 1,820",
        xy=(320.0, float(np.sqrt(b_t * M_t))),
        xytext=(150.0, 2.35),
        ha="center",
        va="center",
        fontsize=7.3,
        weight="bold",
        color=AMBER,
        arrowprops={"arrowstyle": "->", "color": AMBER, "lw": 0.9, "connectionstyle": "arc3,rad=-0.10"},
    )

    ax2.set_xticks([1e-4, 1e-2, 1.0, 1e2, 1e4])
    ax2.set_yticks([1.0, 1e1, 1e2, 1e3, 1e4, 1e5])
    ax2.xaxis.set_minor_locator(LogLocator(base=10.0, subs=()))
    ax2.yaxis.set_minor_locator(LogLocator(base=10.0, subs=()))
    ax2.xaxis.set_minor_formatter(NullFormatter())
    ax2.yaxis.set_minor_formatter(NullFormatter())
    ax2.set_xlabel("Relative tolerance  c")
    ax2.set_ylabel("Allowed residual-slope ratio  R")

    _save_fig(fig, fig_out, "fig03_limits_and_range", png_dir)


def make_fig04_design_quotas(data_dir: Path, fig_out: Path, png_dir: Path | None = None):
    """Fig 4: Uniform vs. two-per-half stratified quota sharp risk across panel sizes."""
    rows = _load_csv(data_dir / "quota_design.csv")
    ns = [12, 13, 19, 21, 24]
    labels, u_r1, q_r1, u_1112, q_1112 = [], [], [], [], []
    for n in ns:
        up = next(r for r in rows if int(r["n"]) == n and r["design"] == "pooled")
        qp = next(r for r in rows if int(r["n"]) == n and r["design"] == "quota")
        labels.append(f"n = {n}\n(h = {up['original_h']})")
        u_r1.append(float(up["rank1_pct"]))
        q_r1.append(float(qp["rank1_pct"]))
        u_1112.append(float(up["first_relaxation_pct"]))
        q_1112.append(float(qp["first_relaxation_pct"]))

    x = np.arange(len(ns))
    fig, ax = plt.subplots(figsize=(6.5, 2.95))
    fig.subplots_adjust(left=0.098, right=0.985, top=0.79, bottom=0.18)

    ax.yaxis.grid(True, color=GRID, lw=0.75, zorder=0)
    ax.set_axisbelow(True)
    ax.axhspan(0, 20, color=TEAL_TINT, zorder=0)
    ax.axhline(20, color=VERMILION, lw=1.2, ls="--", zorder=1)
    ax.text(4.50, 21.3, "20% budget", ha="right", va="bottom", color=VERMILION, fontsize=7.8, weight="semibold")

    # Dumbbell connectors showing stratification inflation
    for i in range(len(ns)):
        # Rank 1 shift (offset left)
        ax.plot([x[i] - 0.14, x[i] - 0.14], [u_r1[i], q_r1[i]], color=TEAL, lw=2.2, zorder=2)
        # 1112 shift (offset right)
        ax.plot([x[i] + 0.14, x[i] + 0.14], [u_1112[i], q_1112[i]], color=ROYAL, lw=2.2, zorder=2)
        delta_r1 = q_r1[i] - u_r1[i]
        delta_1112 = q_1112[i] - u_1112[i]
        # Place rank-1 values and delta cleanly below open circle (zero collision with 20% budget line)
        ax.text(
            x[i] - 0.14,
            u_r1[i] - 2.9,
            f"{u_r1[i]:.1f}\u2192{q_r1[i]:.1f}%\n(+{delta_r1:.1f})",
            ha="center",
            va="top",
            fontsize=6.9,
            color=TEAL,
            weight="semibold",
            linespacing=1.18,
        )
        ax.text(x[i] + 0.14, u_1112[i] - 3.0, f"{u_1112[i]:.1f}", ha="center", va="top", fontsize=7.1, color=ROYAL)
        ax.text(x[i] + 0.14, q_1112[i] + 2.2, f"{q_1112[i]:.1f}% (+{delta_1112:.1f})", ha="center", va="bottom", fontsize=7.1, color=NAVY, weight="bold")

    ax.scatter(x - 0.14, u_r1, s=44, marker="o", facecolors="white", edgecolors=TEAL, lw=1.4, zorder=4, label="Rank 1 (1111), uniform")
    ax.scatter(x - 0.14, q_r1, s=46, marker="o", color=TEAL, edgecolors="white", lw=0.6, zorder=5, label="Rank 1 (1111), 2+2 quota")
    ax.scatter(x + 0.14, u_1112, s=44, marker="D", facecolors="white", edgecolors=ROYAL, lw=1.4, zorder=4, label="Relaxed (1112), uniform")
    ax.scatter(x + 0.14, q_1112, s=46, marker="D", color=ROYAL, edgecolors="white", lw=0.6, zorder=5, label="Relaxed (1112), 2+2 quota")

    ax.set_xlim(-0.58, 4.58)
    ax.set_ylim(0, 65)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_yticks([0, 10, 20, 30, 40, 50, 60])
    ax.set_yticklabels(["0%", "10%", "20%", "30%", "40%", "50%", "60%"])
    ax.set_ylabel("Sharp breach risk (%)")
    handles, leg_labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        leg_labels,
        loc="upper center",
        bbox_to_anchor=(0.54, 0.99),
        ncol=2,
        columnspacing=2.0,
        handletextpad=0.45,
        labelspacing=0.35,
        fontsize=7.9,
    )

    _save_fig(fig, fig_out, "fig04_design_quotas", png_dir)


def make_fig05_empirical_tails(data_dir: Path, fig_out: Path, png_dir: Path | None = None):
    """Fig 5: Observed vs. sharp design-based tail distributions across three sensor regimes."""
    rows = _load_csv(data_dir / "quota_bounds.csv")
    specs = [
        ("air_quality_CO", 8, "A  Urban CO\n(n = 24, d = 0)", False),
        ("london_5to3_NO2", 6, "B  London 5\u21923 raw\n(n = 19, d = 18)", True),
        ("rouen_ase12_QDP_to_SUD3_NO2", 4, "C  Rouen ASE12\n(n = 13, d = 2)", False),
    ]

    fig, axs = plt.subplots(1, 3, figsize=(6.5, 3.12), sharey=True)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.81, bottom=0.295, wspace=0.18)

    for ax, (panel, h_des, title, show_1112) in zip(axs, specs):
        sub1 = [
            r for r in rows
            if r["panel"] == panel and r["design"] == "pooled" and r["ranking"] == "1111"
            and r["c"] == "0.01" and r["endpoint"] == "tail"
        ]
        x = np.array([int(r["h"]) for r in sub1])
        denom = np.array([int(r["denom"]) for r in sub1], dtype=float)
        univ1 = 100.0 * np.array([int(r["universal"]) for r in sub1]) / denom
        orac1 = 100.0 * np.array([int(r["oracle"]) for r in sub1]) / denom
        obs1 = 100.0 * np.array([int(r["observed"]) for r in sub1]) / denom

        ax.set_title(title, loc="left", fontsize=8.0, pad=8, linespacing=1.2)
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, color=GRID, lw=0.75, zorder=0)
        ax.axvline(h_des, color=AMBER, ls=":", lw=1.25, zorder=1)
        ax.text(h_des + 0.35, 92.5, f"h = {h_des}", color=AMBER, fontsize=7.6, weight="semibold")

        ax.plot(x, univ1, "-", color=ROYAL_MID, lw=1.45, zorder=2)
        ax.plot(x, orac1, "--", color=NAVY, lw=1.35, zorder=3)
        ax.scatter(x, obs1, s=22, color=TEAL, edgecolor="white", lw=0.55, zorder=5)

        if show_1112:
            sub2 = [
                r for r in rows
                if r["panel"] == panel and r["design"] == "pooled" and r["ranking"] == "1112"
                and r["c"] == "0.01" and r["endpoint"] == "tail"
            ]
            orac2 = 100.0 * np.array([int(r["oracle"]) for r in sub2]) / denom
            obs2 = 100.0 * np.array([int(r["observed"]) for r in sub2]) / denom
            ax.plot(x, orac2, "-.", color=VERMILION, lw=1.35, zorder=3)
            ax.scatter(x, obs2, s=20, marker="D", color=VERMILION, edgecolor="white", lw=0.5, zorder=4)
            ax.annotate(
                "1112\n(14.2%)",
                xy=(6.15, obs2[5] + 1.0),
                xytext=(8.6, 44.0),
                fontsize=7.2,
                weight="semibold",
                color=VERMILION,
                arrowprops={"arrowstyle": "->", "color": VERMILION, "lw": 0.85},
            )
            ax.annotate(
                "Rank 1\n(5.7%)",
                xy=(6.2, obs1[5] + 0.5),
                xytext=(9.4, 21.0),
                fontsize=7.2,
                weight="semibold",
                color=TEAL,
                arrowprops={"arrowstyle": "->", "color": TEAL, "lw": 0.85},
            )
        elif panel == "air_quality_CO":
            ax.annotate(
                "83.3%\nat h = 1",
                xy=(1.45, obs1[0]),
                xytext=(10.4, 71.0),
                ha="left",
                va="center",
                fontsize=7.2,
                weight="semibold",
                color=TEAL,
                arrowprops={"arrowstyle": "->", "color": TEAL, "lw": 0.9, "connectionstyle": "arc3,rad=-0.10"},
            )
            ax.annotate(
                r"0% for $h \geq 5$",
                xy=(8, 1.5),
                xytext=(9.4, 17.5),
                fontsize=7.2,
                color=SLATE,
                arrowprops={"arrowstyle": "->", "color": SLATE, "lw": 0.8},
            )
        elif panel == "rouen_ase12_QDP_to_SUD3_NO2":
            ax.annotate(
                "16.1%\n(limit 17.6%)",
                xy=(4.15, obs1[3] + 0.8),
                xytext=(5.0, 32.0),
                fontsize=7.2,
                weight="semibold",
                color=TEAL,
                arrowprops={"arrowstyle": "->", "color": TEAL, "lw": 0.85},
            )

        ax.set_xlim(0.3, len(x) + 0.7)
        ax.set_ylim(-4.0, 103.0)
        ax.set_yticks([0, 20, 40, 60, 80, 100])
        ax.set_yticklabels(["0%", "20%", "40%", "60%", "80%", "100%"])
        ax.set_xticks([1, h_des, len(x)])

    axs[0].set_ylabel("Draws with at least h breaches (%)")
    fig.text(0.545, 0.155, "Breach count threshold  h  among omitted units", ha="center", fontsize=8.6, color=NAVY)

    legend_handles = [
        Line2D([0], [0], color=ROYAL_MID, lw=1.5, label="Sharp rank-1 bound (unrestricted d)"),
        Line2D([0], [0], color=NAVY, lw=1.35, ls="--", label="Sharp rank-1 bound (true d)"),
        Line2D([0], [0], marker="o", color="none", mfc=TEAL, mec="white", ms=6, label="Observed rank-1"),
        Line2D([0], [0], color=VERMILION, lw=1.35, ls="-.", marker="D", mfc=VERMILION, mec="white", ms=4.5, label="Relaxed 1112 (Panel B: true-d bound & observed)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.54, 0.008), ncol=2, columnspacing=1.5, fontsize=7.6)

    _save_fig(fig, fig_out, "fig05_empirical_tails", png_dir)


def make_fig06_activation_support(data_dir: Path, opportunities: dict, fig_out: Path, png_dir: Path | None = None):
    """Fig 6: Chronological unit sign profiles and adaptive-branch activation support."""
    summary_rows = {r["panel"]: r for r in _load_csv(data_dir / "quota_panel_summary.csv")}
    ordered = [
        ("air_quality_CO", "Urban CO (Italy)"),
        ("mox_chamber_CO", "Chamber CO"),
        ("rouen_ase4_SUD3_to_QDP_NO2", "Rouen ASE4"),
        ("rouen_ase12_QDP_to_SUD3_NO2", "Rouen ASE12"),
        ("london_3to5_NO2", r"London 3$\rightarrow$5 (raw)"),
        ("london_5to3_NO2", r"London 5$\rightarrow$3 (raw)"),
        ("london_3to5_NO2_converted", r"London 3$\rightarrow$5 (conv.)"),
        ("london_5to3_NO2_converted", r"London 5$\rightarrow$3 (conv.)"),
    ]

    fig = plt.figure(figsize=(6.5, 3.5))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    ax.axis("off")
    ax.set_xlim(-11.0, 42.4)
    ax.set_ylim(-1.75, 9.25)

    ax.text(-10.6, 8.55, "Sensor panel", fontsize=8.5, weight="bold", color=NAVY)
    ax.text(0.0, 8.55, "Chronological eligible units", fontsize=8.5, weight="bold", color=NAVY)
    ax.text(28.0, 8.55, "Enabled\n(a = 3)", ha="center", va="center", fontsize=7.9, weight="bold", color=NAVY)
    ax.text(33.8, 8.55, "Action\nchanged", ha="center", va="center", fontsize=7.9, weight="bold", color=NAVY)
    ax.text(39.4, 8.55, "More\nbreaches", ha="center", va="center", fontsize=7.9, weight="bold", color=NAVY)

    ax.plot([-10.6, 42.0], [7.95, 7.95], color=GRID, lw=0.95)

    for pos in (1, 4, 8, 12, 16, 20, 24):
        ax.text(pos - 0.5, 7.58, str(pos), ha="center", va="center", fontsize=7.4, color=SLATE)

    # Shaded earliest-four prefix
    ax.add_patch(FancyBboxPatch((0.0, -0.42), 4.0, 7.72, boxstyle="square,pad=0", facecolor="#F2F6FA", edgecolor="none", zorder=0))
    ax.plot([4.0, 4.0], [-0.42, 7.30], color=LIGHT_SLATE, lw=0.95, ls=":", zorder=1)

    max_en = max(o["enabled"] for o in opportunities.values())
    for row_idx, (key, label) in enumerate(ordered):
        y = 6.8 - row_idx * 0.96
        if row_idx % 2 == 1:
            ax.add_patch(FancyBboxPatch((-10.6, y - 0.44), 52.6, 0.88, boxstyle="square,pad=0", facecolor="#FAFBFD", edgecolor="none", zorder=0))
        ax.text(-10.5, y, label, fontsize=8.0, va="center", color=NAVY)
        signs = summary_rows[key]["signs"]
        for i, sgn in enumerate(signs):
            col = TEAL if sgn == "P" else VERMILION
            mk = "o" if sgn == "P" else "s"
            sz = 26 if mk == "o" else 21
            ax.scatter([i + 0.5], [y], s=sz, marker=mk, color=col, linewidths=0, zorder=3)

        opp = opportunities[key]
        for x_col, field, bar_col in (
            (28.0, "enabled", TEAL_LIGHT),
            (33.8, "changed", ROYAL_FILL),
            (39.4, "more_breaches", VERM_LIGHT),
        ):
            val = opp[field]
            if val > 0:
                bw = 4.2 * (val / max_en)
                ax.add_patch(
                    FancyBboxPatch(
                        (x_col - 2.1, y - 0.28),
                        max(bw, 0.35),
                        0.56,
                        boxstyle="round,pad=0.02,rounding_size=0.08",
                        facecolor=bar_col,
                        edgecolor="none",
                        zorder=1,
                    )
                )
            ax.text(
                x_col,
                y,
                f"{val:,}",
                ha="center",
                va="center",
                fontsize=8.0,
                weight="bold" if val > 0 else "normal",
                color=NAVY if val > 0 else LIGHT_SLATE,
                zorder=3,
            )

    ax.plot([-10.6, 42.0], [-0.55, -0.55], color=GRID, lw=0.9)
    ly = -1.18
    ax.scatter([-10.1], [ly], s=30, marker="o", color=TEAL)
    ax.text(-9.2, ly, r"Favorable unit ($A_i > 0$)", va="center", fontsize=7.6, color=SLATE)
    ax.scatter([4.0], [ly], s=26, marker="s", color=VERMILION)
    ax.text(4.9, ly, r"Adverse unit ($A_i \leq 0$)", va="center", fontsize=7.6, color=SLATE)
    ax.add_patch(FancyBboxPatch((17.8, ly - 0.16), 1.2, 0.32, boxstyle="square,pad=0", facecolor="#F2F6FA", edgecolor=LIGHT_SLATE, lw=0.7))
    ax.text(19.6, ly, "Shaded band: earliest 4 chronological units", va="center", fontsize=7.6, color=SLATE)

    _save_fig(fig, fig_out, "fig06_activation_support", png_dir)


def _fmt_num(val: float, spec: str) -> str:
    """Format a float with a true LaTeX minus sign when negative."""
    s = f"{abs(val):{spec}}"
    if val < 0 and float(s) > 0:
        return f"$-{s}$"
    return s


def generate_latex_tables(data_dir: Path, main_tab_path: Path, supp_tab_path: Path):
    """Emit exact LaTeX macro tables for the main manuscript and supplementary material."""
    design_rows = _load_csv(data_dir / "quota_design.csv")
    perf_rows = _load_csv(data_dir / "quota_performance.csv")

    def get_perf(panel: str, design: str, c_str: str, rule: str) -> dict:
        return next(
            r for r in perf_rows
            if r["panel"] == panel and r["design"] == design and r["c"] == c_str and r["rule"] == rule
        )

    # Table 1: Uniform vs. 2+2 stratified quota sharp bounds (exact attaining numerators and %)
    t1_lines = []
    for n in (12, 13, 19, 21, 24):
        u = next(r for r in design_rows if int(r["n"]) == n and r["design"] == "pooled")
        q = next(r for r in design_rows if int(r["n"]) == n and r["design"] == "quota")
        nu = comb(n, 4)
        nq = comb((n + 1) // 2, 2) * comb(n // 2, 2)
        fu1, fq1 = Fraction(u["rank1_at_h"]), Fraction(q["rank1_at_h"])
        fu2, fq2 = Fraction(u["first_relaxation_at_h"]), Fraction(q["first_relaxation_at_h"])
        num_u1, num_q1 = fu1 * nu, fq1 * nq
        num_u2, num_q2 = fu2 * nu, fq2 * nq
        assert num_u1.denominator == 1 and num_q1.denominator == 1
        assert num_u2.denominator == 1 and num_q2.denominator == 1
        t1_lines.append(
            f"{n} & {u['original_h']} & {nu:,} & {nq:,} & "
            f"{int(num_u1):,} ({100.0 * float(fu1):.2f}) & {int(num_q1):,} ({100.0 * float(fq1):.2f}) & "
            f"{int(num_u2):,} ({100.0 * float(fu2):.2f}) & {int(num_q2):,} ({100.0 * float(fq2):.2f}) \\\\"
        )

    # Table 2: Observed uniform-draw outcomes across all 8 configurations (c = 0.01)
    panel_labels = [
        ("air_quality_CO", "Urban CO (Italy)"),
        ("mox_chamber_CO", "Chamber CO"),
        ("rouen_ase4_SUD3_to_QDP_NO2", "Rouen ASE4"),
        ("rouen_ase12_QDP_to_SUD3_NO2", "Rouen ASE12"),
        ("london_3to5_NO2", r"London $3\to 5$ (raw)"),
        ("london_5to3_NO2", r"London $5\to 3$ (raw)"),
        ("london_3to5_NO2_converted", r"London $3\to 5$ (converted)$^\dagger$"),
        ("london_5to3_NO2_converted", r"London $5\to 3$ (converted)$^\dagger$"),
    ]
    t2_lines = []
    for pkey, plbl in panel_labels:
        r1 = get_perf(pkey, "pooled", "0.01", "rank1")
        r2 = get_perf(pkey, "pooled", "0.01", "1112")
        cm = get_perf(pkey, "pooled", "0.01", "cap_mean")
        t2_lines.append(
            f"{plbl} & {r1['n']} & {r1['adverse']} & {r1['h']} & {int(r1['draws']):,} & "
            f"{int(r1['any']):,} & {int(r1['tail']):,} & {int(r2['tail']):,} & {int(cm['tail']):,} \\\\"
        )

    # Table 3: Urban CO multi-objective trade-offs (c = 0.01, uniform)
    t3_rules = [
        ("off", "Baseline only (off)"),
        ("full", "Full correction ($x = 1$)"),
        ("mm", "Uncapped minimax"),
        ("rank1", "Rank-1 capped minimax"),
        ("cap_mean", "Rank-1 capped mean"),
    ]
    t3_lines = []
    for rkey, rlbl in t3_rules:
        r = get_perf("air_quality_CO", "pooled", "0.01", rkey)
        t3_lines.append(
            f"{rlbl} & {int(r['breaches']):,} & {int(r['any']):,} & "
            f"{_fmt_num(float(r['mix']), '.4f')} & {_fmt_num(float(r['gain']), '.4f')} & "
            f"{_fmt_num(float(r['downside']), '.4f')} & {_fmt_num(float(r['worst']), '.4f')} \\\\"
        )

    # Table 4: Active-panel multi-objective comparison (c = 0.01, uniform draws)
    t4_panels = [
        ("london_5to3_NO2", r"London $5\to 3$ (raw; $h=6$)"),
        ("london_3to5_NO2_converted", r"London $3\to 5$ (conv.$^\dagger$; $h=7$)"),
        ("london_5to3_NO2_converted", r"London $5\to 3$ (conv.$^\dagger$; $h=6$)"),
    ]
    t4_rules = [
        ("rank1", "Rank-1 minimax"),
        ("1112", r"Relaxed \rn{1112}"),
        ("cap_mean", "Rank-1 capped mean"),
        ("cap", r"Cap only ($s_{(1)}^C$)"),
    ]
    t4_lines = []
    for p_idx, (pkey, plbl) in enumerate(t4_panels):
        for r_idx, (rkey, rlbl) in enumerate(t4_rules):
            r = get_perf(pkey, "pooled", "0.01", rkey)
            p_cell = plbl if r_idx == 0 else ""
            t4_lines.append(
                f"{p_cell} & {rlbl} & {int(r['tail']):,} & {int(r['breaches']):,} & "
                f"{_fmt_num(float(r['mix']), '.4f')} & {_fmt_num(float(r['gain']), '.4f')} & "
                f"{_fmt_num(float(r['downside']), '.4f')} & {_fmt_num(float(r['worst']), '.4f')} \\\\"
            )
        if p_idx < len(t4_panels) - 1:
            t4_lines.append(r"\midrule")

    main_tab_path.parent.mkdir(parents=True, exist_ok=True)
    with main_tab_path.open("w", encoding="utf8", newline="\n") as f:
        for macro, lines in (
            ("designRows", t1_lines),
            ("outcomeRows", t2_lines),
            ("tradeRows", t3_lines),
            ("activeTradeRows", t4_lines),
        ):
            f.write(f"\\newcommand{{\\{macro}}}{{%\n")
            for ln in lines:
                f.write(f"  {ln}%\n")
            f.write("}\n")

    # Supplement Table S1: Full Urban CO comparator suite across c in {0, 0.01, 0.05}
    s1_rules = [
        ("off", "Off"),
        ("half", "Half ($x=0.5$)"),
        ("full", "Full ($x=1$)"),
        ("mean", "Uncapped mean"),
        ("mm", "Uncapped minimax"),
        ("cap", "Cap only ($s_{(1)}^C$)"),
        ("cap_mean", "Capped mean"),
        ("rank1", "Rank-1 minimax"),
    ]
    s1_lines = []
    for c_str in ("0", "0.01", "0.05"):
        for rkey, rlbl in s1_rules:
            r = get_perf("air_quality_CO", "pooled", c_str, rkey)
            s1_lines.append(
                f"{c_str} & {rlbl} & {int(r['breaches']):,} & {int(r['any']):,} & "
                f"{_fmt_num(float(r['mix']), '.4f')} & {_fmt_num(float(r['gain']), '.4f')} & "
                f"{_fmt_num(float(r['downside']), '.4f')} & {_fmt_num(float(r['worst']), '.4f')} \\\\"
            )

    # Supplement Table S2: Stratified 2+2 quota outcomes across all 8 configurations (c = 0.01)
    s2_lines = []
    for pkey, plbl in panel_labels:
        r1 = get_perf(pkey, "quota", "0.01", "rank1")
        r2 = get_perf(pkey, "quota", "0.01", "1112")
        cm = get_perf(pkey, "quota", "0.01", "cap_mean")
        s2_lines.append(
            f"{plbl} & {r1['n']} & {r1['h']} & {int(r1['draws']):,} & "
            f"{int(r1['tail']):,} & {int(r2['tail']):,} & {int(cm['tail']):,} & "
            f"{_fmt_num(float(r1['gain']), '.3f')} & {_fmt_num(float(r2['gain']), '.3f')} & "
            f"{_fmt_num(float(cm['gain']), '.3f')} \\\\"
        )

    # Supplement Table S3: BOF dual-gas paired-moment replay (6B -> 6C, n=6, k=2 and 6C -> 6B, n=4, k=2)
    bof_data = json.loads((data_dir / "bof_joint.json").read_text(encoding="utf8"))["observed"]
    s3_lines = []
    for code, lbl in (("BC", r"6B $\to$ 6C ($n=6, k=2, N=15$)"), ("CB", r"6C $\to$ 6B ($n=4, k=2, N=6$)")):
        for entry in bof_data[code]["profile"]:
            s3_lines.append(
                f"{lbl} & {entry['h']} & {entry['CO']} & {entry['CO2']} & "
                f"{entry['either']} & {entry['distinct']} & {entry['upper_single']} & {entry['upper_either']} \\\\"
            )

    # Supplement Table S4: Panel heterogeneity diagnostics (Q_max/Q_min, median A^2/(BQ), cap range at c=0.01)
    moments_by_panel: dict[str, list[tuple[float, float, float]]] = {}
    for fn in ("air_moments.csv", "mox_moments.csv", "rouen_moments.csv", "london_moments.csv", "london_converted.csv"):
        for r in _load_csv(data_dir / fn):
            moments_by_panel.setdefault(r["panel"], []).append((float(r["B"]), float(r["A"]), float(r["Q"])))
    s4_lines = []
    for pkey, plbl in panel_labels:
        mrows = moments_by_panel[pkey]
        qs = [q for _, _, q in mrows]
        q_ratio = max(qs) / min(qs)
        aligns = [a * a / (b * q) for b, a, q in mrows]
        med_align = statistics.median(aligns)
        caps = [min(1.0, (a + sqrt(a * a + 0.01 * b * q)) / q) for b, a, q in mrows]
        n_adv = sum(a <= 0.0 for _, a, _ in mrows)
        n_lt1 = sum(s < 1.0 for s in caps)
        s4_lines.append(
            f"{plbl} & {len(mrows)} & {n_adv} & {q_ratio:.2f} & {med_align:.4f} & "
            f"$[{min(caps):.4f},\\, {max(caps):.4f}]$ & {n_lt1} \\\\"
        )

    supp_tab_path.parent.mkdir(parents=True, exist_ok=True)
    with supp_tab_path.open("w", encoding="utf8", newline="\n") as f:
        for macro, lines in (
            ("suppAirFullRows", s1_lines),
            ("suppQuotaOutcomeRows", s2_lines),
            ("suppBofRows", s3_lines),
            ("suppDiagRows", s4_lines),
        ):
            f.write(f"\\newcommand{{\\{macro}}}{{%\n")
            for ln in lines:
                f.write(f"  {ln}%\n")
            f.write("}\n")


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=here / "data")
    parser.add_argument("--fig-out", type=Path, default=here.parent / "figures")
    parser.add_argument("--tab-out", type=Path, default=here.parent / "manuscript" / "tables_generated.tex")
    parser.add_argument("--supp-tab-out", type=Path, default=here.parent / "supplement" / "supp_tables_generated.tex")
    parser.add_argument("--png-dir", type=Path, default=None)
    args = parser.parse_args()

    args.fig_out.mkdir(parents=True, exist_ok=True)
    exact_summary = verify_archived_panels(args.data)

    make_fig01_mechanism(args.fig_out, args.png_dir)
    make_fig02_relaxation_price(args.data, args.fig_out, args.png_dir)
    make_fig03_limits_and_range(args.fig_out, args.png_dir)
    make_fig04_design_quotas(args.data, args.fig_out, args.png_dir)
    make_fig05_empirical_tails(args.data, args.fig_out, args.png_dir)
    make_fig06_activation_support(args.data, exact_summary["opportunities"], args.fig_out, args.png_dir)
    generate_latex_tables(args.data, args.tab_out, args.supp_tab_out)
    print("Generated 6 vector figures (PDF + EPS) and exact LaTeX tables.")


if __name__ == "__main__":
    main()
