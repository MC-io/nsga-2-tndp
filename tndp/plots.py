"""Matplotlib figures: Pareto front, convergence, route maps and (with the equity
objective) the ATT-equity trade-off.

Colours follow a fixed, colour-blind-checked categorical order; route i always
gets slot i.  Beyond 8 routes the colours repeat with a different line style
(dashed, then dotted) so no two routes share the same colour + style.  Above
12 routes individual routes are unreadable, so the map instead shows how many
routes use each street link.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .network import TransitNetwork  # noqa: E402

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
STYLES = ["-", "--", ":"]
SEQ_BLUE = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]   # light -> dark

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 9, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2, "legend.frameon": False,
    "legend.fontsize": 8, "font.family": ["Segoe UI", "DejaVu Sans", "sans-serif"],
})


def _route_style(i: int) -> dict:
    return {"color": SERIES[i % len(SERIES)], "linestyle": STYLES[(i // len(SERIES)) % len(STYLES)]}


def best_for_operator(front):
    """Lowest TRT (ties: lowest ATT); the last point of a 2-objective front sorted by ATT."""
    return min(front, key=lambda i: (i.ev.trt, i.ev.att))


# ---------------------------------------------------------------- Pareto front
def plot_pareto_front(front, path: Path) -> None:
    trt = [i.ev.trt for i in front]
    att = [i.ev.att for i in front]
    three = front[0].ev.equity is not None      # the ATT-TRT projection of a 3-D front is not a curve
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    if not three:
        ax.plot(trt, att, "-", color=SERIES[0], lw=1.5, zorder=2)
    ax.plot(trt, att, "o", color=SERIES[0], ms=5, mec=SURFACE, mew=1.2, zorder=3)
    for ind, text, ha, dx, dy in ((front[0], "Best for passengers", "left", 10, 6),
                                  (best_for_operator(front), "Best for operator", "left", 10, 6)):
        ax.annotate(f"{text}\nATT {ind.ev.att:.2f} · TRT {ind.ev.trt:.0f}",
                    (ind.ev.trt, ind.ev.att), xytext=(dx, dy), textcoords="offset points",
                    ha=ha, va="bottom", fontsize=8, color=INK_2)
    ax.set_xlabel("Operator cost: total route time (TRT)")
    ax.set_ylabel("Passenger cost: average travel time (ATT)")
    ax.set_title(f"Pareto front · {len(front)} route sets" + (" (ATT-TRT projection)" if three else ""), pad=10)
    ax.margins(x=0.12, y=0.12)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# ----------------------------------------------------------------- convergence
def plot_convergence(history: list[dict], path: Path) -> None:
    """Three small multiples sharing the generation axis (different units, so no
    shared y-axis)."""
    gens = [h["generation"] for h in history]
    panels = [("hypervolume", "Hypervolume (higher is better)"),
              ("best_att", "Best ATT on the front (lower is better)"),
              ("best_trt", "Best TRT on the front (lower is better)")]
    fig, axes = plt.subplots(3, 1, figsize=(6.4, 6.8), sharex=True)
    for ax, (key, title) in zip(axes, panels):
        ys = [h[key] for h in history]
        ax.plot(gens, ys, color=SERIES[0], lw=1.5, drawstyle="steps-post" if key != "hypervolume" else "default")
        ax.set_title(title, fontsize=10, pad=6)
        finite = [y for y in ys if math.isfinite(y)]
        if finite:
            ax.annotate(f"{finite[-1]:.2f}", (gens[-1], finite[-1]), xytext=(4, 0),
                        textcoords="offset points", va="center", fontsize=8, color=INK_2)
    axes[-1].set_xlabel("Generation")
    axes[-1].margins(x=0.06)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


# ------------------------------------------------------------------ route maps
def node_positions(net: TransitNetwork) -> np.ndarray:
    """Node coordinates if given, otherwise a layout from classical MDS on the
    travel-time distance matrix (nodes far apart in time are far apart on paper)."""
    if net.coords is not None and len(net.coords) == net.n:
        return np.asarray(net.coords, dtype=float)[:, :2]
    d2 = net.dist ** 2
    j = np.eye(net.n) - 1.0 / net.n
    b = -0.5 * j @ d2 @ j
    vals, vecs = np.linalg.eigh(b)
    top = np.argsort(vals)[::-1][:2]
    return vecs[:, top] * np.sqrt(np.maximum(vals[top], 0))


MAX_ROUTES_DRAWN = 12      # above this, draw how many routes use each link instead
LOAD_BINS = [(1, 1, "1 route"), (2, 3, "2-3 routes"), (4, 6, "4-6 routes"), (7, 10 ** 9, "7+ routes")]
LOAD_RAMP = ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]   # one hue, light -> dark
LOAD_WIDTH = [1.2, 2.0, 3.0, 4.2]


def _draw_nodes(ax, net: TransitNetwork, pos: np.ndarray) -> None:
    if net.n <= 40:
        for s in range(net.n):
            ax.plot(*pos[s], "o", ms=11, color=SURFACE, mec=INK_2, mew=1, zorder=3)
            ax.text(*pos[s], str(s), ha="center", va="center", fontsize=6.5, color=INK, zorder=4)
    else:  # too many nodes to label legibly
        ax.plot(pos[:, 0], pos[:, 1], "o", ms=3.5, color=INK_2, mec=SURFACE, mew=0.6, zorder=3, ls="none")


def _draw_line_load(ax, net: TransitNetwork, routes, pos: np.ndarray, title: str) -> None:
    """Large route sets: each street link coloured and sized by how many routes run on it."""
    load: dict[tuple[int, int], int] = {}
    for r in routes:
        for a, b in zip(r, r[1:]):
            e = (min(a, b), max(a, b))
            load[e] = load.get(e, 0) + 1
    for u in range(net.n):
        for v in net.adj[u]:
            if u < v and (u, v) not in load:
                ax.plot(*zip(pos[u], pos[v]), color=GRID, lw=1.5, solid_capstyle="round", zorder=1)
    for e, k in sorted(load.items(), key=lambda kv: kv[1]):   # heaviest on top
        b = next(i for i, (lo, hi, _) in enumerate(LOAD_BINS) if lo <= k <= hi)
        ax.plot(*zip(pos[e[0]], pos[e[1]]), color=LOAD_RAMP[b], lw=LOAD_WIDTH[b],
                solid_capstyle="round", zorder=2)
    _draw_nodes(ax, net, pos)
    ax.plot([], [], color=GRID, lw=1.5, label="no route")
    for (_, _, label), c, w in zip(LOAD_BINS, LOAD_RAMP, LOAD_WIDTH):
        ax.plot([], [], color=c, lw=w, label=label)
    ax.set_title(title, fontsize=10, pad=8)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=5, handlelength=2.2, fontsize=8)


def _draw_network(ax, net: TransitNetwork, routes, pos: np.ndarray, title: str) -> None:
    edge_len = np.median([np.linalg.norm(pos[u] - pos[v]) for u in range(net.n) for v in net.adj[u]])
    gap = 0.07 * edge_len

    for u in range(net.n):
        for v in net.adj[u]:
            if u < v:
                ax.plot(*zip(pos[u], pos[v]), color=GRID, lw=3, solid_capstyle="round", zorder=1)

    # Routes sharing a street link are drawn side by side.
    users: dict[tuple[int, int], list[int]] = {}
    for i, r in enumerate(routes):
        for a, b in zip(r, r[1:]):
            users.setdefault((min(a, b), max(a, b)), []).append(i)
    for i, r in enumerate(routes):
        style = _route_style(i)
        for a, b in zip(r, r[1:]):
            e = (min(a, b), max(a, b))
            p, q = pos[e[0]], pos[e[1]]
            normal = np.array([-(q - p)[1], (q - p)[0]]) / max(np.linalg.norm(q - p), 1e-12)
            k = users[e].index(i) - (len(users[e]) - 1) / 2
            off = normal * k * gap
            ax.plot(*zip(p + off, q + off), lw=2, solid_capstyle="round", zorder=2, **style)
        ax.plot([], [], lw=2, label=f"R{i + 1}: {'-'.join(map(str, r))}", **style)

    _draw_nodes(ax, net, pos)

    ax.set_title(title, fontsize=10, pad=8)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=1 if len(routes) <= 8 else 2,
              handlelength=2.2, fontsize=7.5)


def plot_route_maps(net: TransitNetwork, front, path: Path) -> None:
    pos = node_positions(net)
    picks = [("Best for passengers", front[0]), ("Best for operator", best_for_operator(front))]
    fig, axes = plt.subplots(1, 2, figsize=(12, 7.2))
    many = len(front[0].routes) > MAX_ROUTES_DRAWN
    for ax, (label, ind) in zip(axes, picks):
        e = ind.ev
        title = f"{label}\nATT {e.att:.2f} · TRT {e.trt:.0f} · direct trips {e.d0:.0f}%"
        if many:
            _draw_line_load(ax, net, ind.routes, pos,
                            title + "\nRoutes per street link (full list in pareto_front.csv)")
        else:
            _draw_network(ax, net, ind.routes, pos, title)
    fig.tight_layout()
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------ equity trade-off
LOG_LABEL = "Equity f3_log: mean log accessibility (higher is better)"
F3_LABELS = {"theil": "Equity f3: Theil index of accessibility (lower is fairer)",
             "log": LOG_LABEL,
             "atk2": "Equity f3_atk2: sum p_z / A_z (lower is better)",
             "worst20": "Equity: mean accessibility of the worst-served 20% (higher is better)"}


def f3_label(ev) -> str:
    """Axis label of the optimised equity measure (worst20 with its share q)."""
    if ev.equity_measure == "worst20":
        return f"Equity: mean accessibility of the worst-served {100 * ev.worst_q:g}% (higher is better)"
    return F3_LABELS[ev.equity_measure]


def plot_equity_tradeoff(points, path: Path, comparison=None, title: str | None = None,
                         labels=("ATT, TRT, f3", "ATT, TRT (f3 evaluated afterwards)"),
                         f3_label: str = "Equity f3: Theil index of accessibility (lower is fairer)") -> None:
    """ATT against f3 (left) and against the worst-served 20% accessibility (right),
    coloured by TRT.  ``points`` and ``comparison`` are (att, trt, f3, worst20) tuples;
    the comparison set is drawn as muted hollow markers behind."""
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("seq_blue", SEQ_BLUE)
    pts = np.asarray(points, dtype=float)
    cmp_ = np.asarray(comparison, dtype=float) if comparison is not None and len(comparison) else None
    trts = pts[:, 1] if cmp_ is None else np.concatenate([pts[:, 1], cmp_[:, 1]])
    norm = plt.Normalize(trts.min(), trts.max())
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    panels = [(2, f3_label),
              (3, "Mean accessibility of the worst-served 20% (higher is better)")]
    for ax, (col, ylabel) in zip(axes, panels):
        if cmp_ is not None:
            ax.scatter(cmp_[:, 0], cmp_[:, col], s=22, facecolors="none", edgecolors=MUTED,
                       linewidths=0.8, zorder=2, label=labels[1])
        sc = ax.scatter(pts[:, 0], pts[:, col], c=pts[:, 1], cmap=cmap, norm=norm, s=30,
                        edgecolors=SURFACE, linewidths=0.8, zorder=3, label=labels[0])
        ax.set_xlabel("Passenger cost: average travel time (ATT)")
        ax.set_ylabel(ylabel)
        ax.margins(x=0.05, y=0.08)
    if cmp_ is not None:
        axes[0].legend(loc="upper right", handletextpad=0.3)
    cb = fig.colorbar(sc, ax=axes, shrink=0.9, pad=0.02)
    cb.set_label("Operator cost: total route time (TRT)", color=INK_2, fontsize=9)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=8, color=MUTED, labelcolor=INK_2)
    axes[0].set_title(title or f"ATT-equity trade-off · {len(pts)} route sets", pad=10)
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_front_comparison(series: dict, path: Path, worst20_ref: float, title: str) -> None:
    """Two formulations' fronts side by side: ATT against the worst-served 20% accessibility
    (left, with the reference network's value as a line) and TRT against ATT (right).
    ``series`` maps a label to (att, trt, worst20) tuples; colours follow the fixed order."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for k, (lab, pts) in enumerate(series.items()):
        a = np.asarray(pts, dtype=float)
        for ax, (x, y) in zip(axes, ((0, 2), (1, 0))):
            ax.scatter(a[:, x], a[:, y], s=24, color=SERIES[k], edgecolors=SURFACE, linewidths=0.8,
                       alpha=0.85, zorder=3 + k, label=lab)
    axes[0].axhline(worst20_ref, color=INK_2, lw=1, ls="--", zorder=2)
    axes[0].annotate("R_ref", (axes[0].get_xlim()[1], worst20_ref), xytext=(-4, 4), textcoords="offset points",
                     ha="right", va="bottom", fontsize=8, color=INK_2)
    axes[0].set_xlabel("Passenger cost: average travel time (ATT)")
    axes[0].set_ylabel("Mean accessibility of the worst-served 20% (higher is better)")
    axes[1].set_xlabel("Operator cost: total route time (TRT)")
    axes[1].set_ylabel("Passenger cost: average travel time (ATT)")
    axes[0].legend(loc="lower left", handletextpad=0.3)
    axes[0].set_title(title, pad=10)
    fig.tight_layout()
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)


def save_all_plots(out: Path, net: TransitNetwork, front, history) -> list[Path]:
    paths = [out / "pareto_front.png", out / "convergence.png", out / "route_maps.png"]
    plot_pareto_front(front, paths[0])
    plot_convergence(history, paths[1])
    plot_route_maps(net, front, paths[2])
    if front[0].ev.equity is not None:
        paths.append(out / "equity_tradeoff.png")
        plot_equity_tradeoff([(i.ev.att, i.ev.trt, i.ev.equity, i.ev.worst20) for i in front], paths[-1],
                             f3_label=f3_label(front[0].ev))
    return paths
