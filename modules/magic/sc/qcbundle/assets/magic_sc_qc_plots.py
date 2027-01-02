"""Figures of the quality control and the doublet calls of single-cell samples.

One file for the module that writes the figures (SC_QCBUNDLE) and for a notebook that redraws them.
Every function takes its data and the settings of plot_settings(); none uses a global. Static figures
are Matplotlib figures in the light style, made without pyplot. A figure of aggregated numbers has an
interactive variant beside it, <name>_interactive(), a plotly figure drawn from the same table.

The data are the tables of the bundle and, for the per-cell figures, the obs of its checkpoint with
the coordinates umap_1 and umap_2 as columns (cells_of()). Per-cell figures draw the cells marked
in_plot_subsample. Cells of clusters are drawn in an order made from the seed, so that no cluster lies
on top; cells that are not kept are drawn over the others, which would hide them.

A figure with a panel or a place per sample draws the samples given as `samples`, a page of
panel_pages(). Without them it draws the first page, and metric_violins() every sample.
"""
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator

STATES = ("kept", "failed QC", "consensus doublet")
CALLERS = {"scdblfinder": "scDblFinder", "doubletdetection": "DoubletDetection", "solo_or_scrublet": "SOLO or Scrublet"}
CALLER_NAMES = {"scdblfinder": "scDblFinder", "doubletdetection": "DoubletDetection", "solo": "SOLO", "scrublet": "Scrublet", "consensus": "Consensus"}
GATES = {
    "ambient_emptied": "no count after ambient removal", "low_counts": "too few counts", "high_counts": "too many counts",
    "low_genes": "too few genes", "high_genes": "too many genes", "high_mito": "mitochondrial share", "high_ribo": "ribosomal share",
    "high_hb": "hemoglobin share",
}
# column: label, logarithmic axis
METRICS = {
    "n_counts": ("Counts per cell", True), "n_genes": ("Genes per cell", True), "pct_counts_mito": ("Mitochondrial counts (%)", False),
    "pct_counts_ribo": ("Ribosomal counts (%)", False), "pct_counts_hb": ("Hemoglobin counts (%)", False),
    "pct_counts_malat1": ("MALAT1 counts (%)", False), "pct_counts_intronic": ("Intronic counts (%)", False),
    "pct_counts_exogenous": ("Exogenous counts (%)", False),
}


# --------------------------------------------------------------------------------- settings
def plot_settings(conventions=None):
    """The limits and looks of the figures: the defaults, with what a conventions file (parsed, as a
    dict) sets under figures."""
    figures = (conventions or {}).get("figures") or {}
    panels = figures.get("embedding") or {}
    return {
        "dpi": figures.get("static_dpi", 150),
        # more cells than this in a run: per-cell figures draw a subsample of this size
        "max_cells": panels.get("max_points", 200000),
        # a page of a figure with a panel per sample has this many samples
        "max_sample_panels": panels.get("max_samples", 12),
        "states": {"kept": "#257de0", "failed QC": "#f47230", "consensus doublet": "#00b894"},
        "bar": "#257de0",
        "clusters": ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#bcbd22", "#17becf", "#aec7e8",
                     "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5", "#c49c94", "#f7b6d2", "#dbdb8d", "#9edae5"],
        "further_clusters": "#9c9c9c",
        "ramp": ["#ffffff", "#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"],
        "ink": "#191919", "muted": "#666666", "grid": "#e7e7e7", "axis": "#c2c2c2", "surface": "#ffffff",
    }


# ------------------------------------------------------------------------------------- data
def cells_of(obs, umap):
    """The cells the per-cell figures draw: obs of the checkpoint with its UMAP coordinates."""
    cells = obs.assign(umap_1=umap[:, 0], umap_2=umap[:, 1])
    return cells[cells["in_plot_subsample"].to_numpy(dtype=bool)]


def state_of(cells):
    """What became of each cell. A consensus doublet that also fails a gate counts as failed, and one
    that is kept (doublets only flagged) still shows as a doublet."""
    doublet = cells["doublet_consensus"].to_numpy(dtype=bool)
    return np.where(~cells["qc_pass"].to_numpy(dtype=bool), STATES[1], np.where(doublet, STATES[2], STATES[0]))


def panel_samples(samples, settings):
    """The samples of the first page of the figures with a panel per sample, in the order given."""
    return list(samples)[: settings["max_sample_panels"]]


def panel_pages(samples, settings):
    """All the samples, in the order given, as the pages of the figures with a panel per sample."""
    samples, size = list(samples), settings["max_sample_panels"]
    return [samples[start : start + size] for start in range(0, len(samples), size)]


def _samples_drawn(cells, settings, samples):
    """The samples of a page; without one the first samples that have cells to draw."""
    return list(samples) if samples is not None else panel_samples(_named(cells["sample"], set(cells["sample"])), settings)


# ----------------------------------------------------------------------------------- pieces
def _figure(width, height, settings):
    return Figure(figsize=(width, height), facecolor=settings["surface"], layout="constrained")


def _style(ax, settings, grid=None):
    ax.set_facecolor(settings["surface"])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(settings["axis"])
    ax.tick_params(colors=settings["muted"], labelsize=8)
    ax.xaxis.label.set_color(settings["muted"])
    ax.yaxis.label.set_color(settings["muted"])
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis=grid, color=settings["grid"], linewidth=0.8)


def _title(ax, text, settings):
    ax.set_title(text, fontsize=9, color=settings["ink"], loc="left")


def _legend(fig, colours, settings):
    handles = [Patch(facecolor=colour, label=label) for label, colour in colours.items()]
    fig.legend(handles=handles, loc="outside upper left", ncols=len(handles), frameon=False, fontsize=8, labelcolor=settings["muted"])


def _note(ax, text, settings):
    ax.text(0.5, 0.5, text, transform=ax.transAxes, ha="center", va="center", fontsize=8, color=settings["muted"])


def _empty_panel(ax, sample, text, settings):
    """A panel that says why it holds nothing."""
    ax.set_xticks([])
    ax.set_yticks([])
    _style(ax, settings)
    _title(ax, sample, settings)
    _note(ax, text, settings)


def _grid(n, columns, width, height, settings):
    """A figure of n panels and its axes; the places left over stay empty."""
    columns = min(columns, max(1, n))
    rows = -(-n // columns)
    fig = _figure(width * columns, height * rows + 0.5, settings)
    axes = fig.subplots(rows, columns, squeeze=False).ravel()
    for ax in axes[n:]:
        ax.set_axis_off()
    return fig, axes[:n]


def _rows(fig_rows):
    """The height of a figure with a bar per row."""
    return 1.3 + 0.28 * max(3, fig_rows)


def _log_ticks(low, high):
    """Round numbers between two values, spread for a logarithmic axis."""
    decades = range(int(np.floor(np.log10(low))), int(np.ceil(np.log10(high))) + 1)
    for steps in ((1,), (1, 3), (1, 2, 5), tuple(range(1, 10))):
        ticks = [s * 10.0 ** d for d in decades for s in steps if low <= s * 10.0 ** d <= high]
        if len(ticks) >= 3:
            return ticks[:: -(-len(ticks) // 6)]
    return [float(v) for v in np.unique(np.linspace(low, high, 4).round())]


def _shuffled(cells, seed):
    return cells.iloc[np.random.default_rng(seed).permutation(len(cells))]


def _scatter(ax, x, y, colours, n, scale=1.0):
    # points are drawn as an image inside the PDF, which would otherwise hold every one of them
    ax.scatter(x, y, c=colours, s=scale * min(9.0, max(0.6, 9000 / max(1, n))), linewidths=0, alpha=0.8, rasterized=True)


def _scatter_states(ax, cells, x, y, settings):
    """The cells by what became of them, the few that are not kept on top."""
    states = state_of(cells)
    for state in STATES:
        own = cells[states == state]
        _scatter(ax, own[x], own[y], settings["states"][state], len(cells), 1.0 if state == STATES[0] or len(cells) < 1000 else 3.0)


def _named(sample, ids):
    return [str(s) for s in sample.cat.categories if s in ids] if hasattr(sample, "cat") else ids


# ------------------------------------------------------------------- cells kept, per sample
def _attrition_parts(samples):
    """Cells kept, failed and removed as doublets per sample."""
    called, passed, kept = (samples[c].to_numpy(dtype=float) for c in ("cells_called", "cells_qc_pass", "cells_kept"))
    return dict(zip(STATES, (kept, called - passed, passed - kept)))


def attrition(samples, settings):
    """Bars of the called cells of each sample: kept, failed in a gate, removed as doublets."""
    fig = _figure(8, _rows(len(samples)), settings)
    ax = fig.subplots()
    y, left = np.arange(len(samples)), np.zeros(len(samples))
    for state, cells in _attrition_parts(samples).items():
        ax.barh(y, cells, left=left, height=0.62, color=settings["states"][state], edgecolor=settings["surface"], linewidth=1.5)
        left += cells
    for i, (called, kept) in enumerate(zip(samples["cells_called"], samples["cells_kept"])):
        text = f"{100 * kept / called:.1f}% kept" if called else "no called cells"
        ax.annotate(text, (called, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8, color=settings["ink"])
    ax.set_yticks(y, samples["sample"])
    ax.set_ylim(len(samples) - 0.4, -0.6)
    ax.set_xlim(0, max(1.0, left.max() if len(left) else 1.0) * 1.16)
    ax.set_xlabel("Called cells")
    _style(ax, settings, "x")
    _legend(fig, settings["states"], settings)
    return fig


def attrition_interactive(samples, settings):
    import plotly.graph_objects as go

    fig = go.Figure()
    for state, cells in _attrition_parts(samples).items():
        share = 100 * np.divide(cells, samples["cells_called"], out=np.zeros(len(samples)), where=samples["cells_called"].to_numpy() > 0)
        fig.add_bar(
            y=samples["sample"].tolist(), x=cells.tolist(), name=state, orientation="h", customdata=share.round(1).tolist(),
            marker={"color": settings["states"][state], "line": {"color": settings["surface"], "width": 2}},
            hovertemplate="%{y}<br>" + state + ": %{x:,} cells (%{customdata}%)<extra></extra>",
        )
    fig.update_layout(barmode="stack")
    return _interactive_look(fig, "Called cells", len(samples), settings)


def _interactive_look(fig, x_title, rows, settings):
    fig.update_layout(
        plot_bgcolor=settings["surface"], paper_bgcolor=settings["surface"], font={"color": settings["muted"], "size": 12},
        height=int(150 + 26 * max(4, rows)), margin={"l": 10, "r": 20, "t": 40, "b": 40}, legend={"orientation": "h", "y": 1.08, "x": 0},
        bargap=0.35,
    )
    fig.update_xaxes(gridcolor=settings["grid"], zerolinecolor=settings["axis"])
    fig.update_xaxes(title_text=x_title, row=None, col=None)
    fig.update_yaxes(autorange="reversed", automargin=True, type="category")
    return fig


# --------------------------------------------------------------------- cells failing a gate
def _gate_shares(gates):
    """Samples by gates: the percentage of the called cells that fail the gate."""
    order = [g for g in GATES if g in set(gates["gate"])]
    return 100 * gates.pivot(index="sample", columns="gate", values="fraction_failing").reindex(index=gates["sample"].unique(), columns=order)


def _ramp(settings):
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list("share", settings["ramp"])


def gates(gate_table, settings):
    """The share of the called cells that fails each gate, a cell counted in every gate it fails."""
    shares = _gate_shares(gate_table)
    fig = _figure(8.5, _rows(len(shares)) + 1.1, settings)
    ax = fig.subplots()
    top = max(5.0, np.nanmax(shares.to_numpy(dtype=float), initial=0.0))
    image = ax.imshow(np.ma.masked_invalid(shares.to_numpy(dtype=float)), cmap=_ramp(settings), vmin=0, vmax=top, aspect="auto")
    if len(shares) <= 40:
        for (i, j), value in np.ndenumerate(shares.to_numpy(dtype=float)):
            if np.isfinite(value):
                ax.text(j, i, f"{value:.1f}", ha="center", va="center", fontsize=7.5, color=settings["surface"] if value > 0.6 * top else settings["ink"])
    for i in np.flatnonzero(shares.isna().all(axis=1)):
        ax.text(0, i, "no called cells", ha="center", va="center", fontsize=7.5, color=settings["muted"])
    ax.set_xticks(range(shares.shape[1]), [GATES[g] for g in shares.columns], rotation=30, ha="right")
    ax.set_yticks(range(len(shares)), shares.index)
    _style(ax, settings)
    bar = fig.colorbar(image, ax=ax, shrink=0.8)
    bar.set_label("Cells failing (%)", fontsize=8, color=settings["muted"])
    bar.ax.tick_params(labelsize=8, colors=settings["muted"])
    bar.outline.set_visible(False)
    return fig


def gates_interactive(gate_table, settings):
    import plotly.graph_objects as go

    shares = _gate_shares(gate_table)
    steps = [[i / (len(settings["ramp"]) - 1), colour] for i, colour in enumerate(settings["ramp"])]
    values = [[None if np.isnan(v) else round(v, 2) for v in row] for row in shares.to_numpy(dtype=float)]
    fig = go.Figure(go.Heatmap(
        z=values, x=[GATES[g] for g in shares.columns], y=shares.index.tolist(), colorscale=steps, zmin=0, xgap=2, ygap=2,
        colorbar={"title": {"text": "Cells failing (%)"}}, hovertemplate="%{y}<br>%{x}: %{z}% of the called cells<extra></extra>",
    ))
    return _interactive_look(fig, None, len(shares) + 3, settings)


# ------------------------------------------------------------------- metrics and thresholds
def _density(values, low, high, bins=80):
    """A smoothed histogram on a common grid, its peak 1; it takes any values, all equal ones too."""
    counts, edges = np.histogram(values, bins=bins, range=(low, high))
    kernel = np.exp(-0.5 * (np.arange(-6, 7) / 2.0) ** 2)
    smooth = np.convolve(counts, kernel / kernel.sum(), mode="same")
    return (edges[:-1] + edges[1:]) / 2, smooth / smooth.max()


def metric_violins(cells, thresholds, settings, samples=None):
    """Per metric the distribution over the called cells of each sample, with its median and the
    limits that were applied. Without `samples` every sample with cells is drawn; with them the axes
    span the values of these samples."""
    if samples is None:
        samples = [s for s in cells["sample"].cat.categories if (cells["sample"] == s).any()]
    else:
        cells = cells[cells["sample"].isin(samples).to_numpy()]
    shown = [m for m in METRICS if cells[m].notna().any()]
    if not shown:
        fig = _figure(7, 2, settings)
        ax = fig.subplots()
        ax.set_axis_off()
        _note(ax, "no cells drawn", settings)
        return fig
    fig = _figure(min(30, max(7, 2.2 + 0.55 * len(samples))), 1.75 * len(shown) + 0.7, settings)
    axes = fig.subplots(len(shown), 1, squeeze=False, sharex=True).ravel()
    by_sample = {s: cells[(cells["sample"] == s).to_numpy()] for s in samples}
    limits = thresholds.dropna(subset=["applied"])
    for ax, metric in zip(axes, shown):
        label, logarithmic = METRICS[metric]
        scale = np.log10 if logarithmic else np.asarray
        drawn = {}
        for s, own in by_sample.items():
            values = own[metric].dropna().to_numpy(dtype=float)
            drawn[s] = scale(values[values > 0] if logarithmic else values)
        pooled = np.concatenate(list(drawn.values()))
        low, high = pooled.min(), pooled.max()
        room = 0.05 * (high - low) or 0.5
        for x, s in enumerate(samples):
            if not drawn[s].size:
                continue
            grid, width = _density(drawn[s], low - room, high + room)
            # one step beyond the values on either side, so that equal values have a shape as well
            step = grid[1] - grid[0]
            inside = (grid >= drawn[s].min() - step) & (grid <= drawn[s].max() + step)
            ax.fill_betweenx(grid[inside], x - 0.4 * width[inside], x + 0.4 * width[inside], color=settings["bar"], alpha=0.35, linewidth=0)
            ax.plot(x, np.median(drawn[s]), "o", color=settings["bar"], markersize=5, markeredgecolor=settings["surface"])
            for limit in limits.loc[(limits["sample"] == s) & (limits["metric"] == metric), "applied"]:
                if limit > 0 or not logarithmic:
                    ax.plot([x - 0.44, x + 0.44], [scale(limit)] * 2, color=settings["ink"], linewidth=1.3, linestyle=(0, (3, 1.5)))
        if logarithmic:
            ticks = _log_ticks(10 ** low, 10 ** high)
            ax.set_yticks(np.log10(ticks), [f"{v:,.0f}" for v in ticks])
        ax.set_ylabel(label.replace(" counts (", chr(10) + "counts ("), fontsize=8)
        _style(ax, settings, "y")
    axes[-1].set_xticks(range(len(samples)), samples, rotation=45 if len(samples) > 6 else 0, ha="right" if len(samples) > 6 else "center")
    handles = [
        Line2D([], [], marker="o", linestyle="", color=settings["bar"], label="median of the called cells"),
        Line2D([], [], color=settings["ink"], linewidth=1.3, linestyle=(0, (3, 1.5)), label="limit applied"),
    ]
    fig.legend(handles=handles, loc="outside upper left", ncols=2, frameon=False, fontsize=8, labelcolor=settings["muted"])
    return fig


def metric_quantiles_interactive(quantiles, metric, settings):
    """Boxes of one metric per sample from the table of quantiles: the middle half, the median, and
    whiskers from the 5th to the 95th percentile, for the called and for the kept cells."""
    import plotly.graph_objects as go

    label, logarithmic = METRICS[metric]
    fig = go.Figure()
    for which, colour in (("called", settings["axis"]), ("kept", settings["states"]["kept"])):
        t = quantiles[(quantiles["metric"] == metric) & (quantiles["cells"] == which)].dropna(subset=["median"])
        fig.add_box(
            x=t["sample"].tolist(), name=which + " cells", marker_color=colour, line={"width": 1.5},
            lowerfence=t["q05"].tolist(), q1=t["q25"].tolist(), median=t["median"].tolist(), q3=t["q75"].tolist(), upperfence=t["q95"].tolist(),
        )
    fig.update_layout(
        boxmode="group", plot_bgcolor=settings["surface"], paper_bgcolor=settings["surface"], font={"color": settings["muted"], "size": 12},
        height=420, margin={"l": 10, "r": 20, "t": 40, "b": 40}, legend={"orientation": "h", "y": 1.08, "x": 0},
    )
    fig.update_yaxes(title_text=label, type="log" if logarithmic else "linear", gridcolor=settings["grid"])
    return fig


def counts_against_genes(cells, settings, samples=None):
    """Per sample the genes against the counts of each cell, by what became of the cell."""
    samples = _samples_drawn(cells, settings, samples)
    fig, axes = _grid(len(samples), 4, 2.7, 2.6, settings)
    for ax, s in zip(axes, samples):
        own = cells[((cells["sample"] == s) & (cells["n_counts"] > 0)).to_numpy()]
        if not len(own):
            _empty_panel(ax, s, "no cells drawn", settings)
            continue
        _scatter_states(ax, own, "n_counts", "n_genes", settings)
        ax.set_xscale("log")
        ax.set_yscale("log")
        for axis, values in ((ax.xaxis, own["n_counts"]), (ax.yaxis, own["n_genes"])):
            axis.set_minor_locator(NullLocator())
            axis.set_ticks(_log_ticks(values.min(), values.max()))
            axis.set_major_formatter(lambda v, _pos: f"{v:,.0f}")
        ax.set_xlabel("Counts", fontsize=8)
        ax.set_ylabel("Genes", fontsize=8)
        _style(ax, settings)
        _title(ax, s, settings)
    _legend(fig, settings["states"], settings)
    return fig


# --------------------------------------------------------------------------------- doublets
def doublet_scores(cells, settings, samples=None):
    """Per sample and caller the distribution of the scores of singlets and doublets."""
    samples = _samples_drawn(cells, settings, samples)
    fig = _figure(9, 1.75 * len(samples) + 0.6, settings)
    axes = fig.subplots(len(samples), len(CALLERS), squeeze=False)
    colours = {"singlet": settings["states"]["kept"], "doublet": settings["states"]["failed QC"]}
    for row, s in zip(axes, samples):
        own = cells[(cells["sample"] == s).to_numpy()]
        for ax, (caller, name) in zip(row, CALLERS.items()):
            scores, calls = own[caller + "_score"], own[caller + "_call"].astype(object)
            third = own["third_caller"].dropna().unique() if caller == "solo_or_scrublet" else []
            _title(ax, f"{s}: {CALLER_NAMES[third[0]] if len(third) else name}", settings)
            _style(ax, settings, "y")
            if not scores.notna().any():
                ax.set_xticks([])
                ax.set_yticks([])
                _note(ax, "no scores", settings)
                continue
            edges = np.histogram_bin_edges(scores.dropna().to_numpy(dtype=float), bins=40)
            ax.hist([scores[(calls == call).to_numpy()].to_numpy(dtype=float) for call in colours], bins=edges, stacked=True, color=list(colours.values()))
            # doublets are few beside the singlets
            ax.set_yscale("symlog", linthresh=10)
            ax.yaxis.set_major_formatter(lambda v, _pos: f"{v:,.0f}")
            ax.set_ylabel("Cells", fontsize=8)
            ax.set_xlabel("Score", fontsize=8)
    _legend(fig, colours, settings)
    return fig


def _rate_panels(doublets):
    """The callers in their order (the third is SOLO or Scrublet), each with its rows."""
    names = [c for c in CALLER_NAMES if (doublets["caller"] == c).any()]
    captures = list(dict.fromkeys(doublets["capture_id"]))
    return captures, {c: doublets[doublets["caller"] == c].set_index("capture_id").reindex(captures) for c in names}


def doublet_rates(doublets, settings):
    """The share of cells each caller and the consensus call doublets in every capture, beside the rate
    expected for its number of cells."""
    captures, panels = _rate_panels(doublets)
    fig = _figure(2.3 * len(panels) + 1.6, _rows(len(captures)), settings)
    axes = fig.subplots(1, len(panels), squeeze=False, sharey=True).ravel()
    y = np.arange(len(captures))
    for ax, (caller, rows) in zip(axes, panels.items()):
        rate = 100 * rows["doublet_rate"].to_numpy(dtype=float)
        expected = 100 * rows["expected_rate"].to_numpy(dtype=float)
        ax.barh(y, np.nan_to_num(rate), height=0.55, color=settings["bar"])
        ax.scatter(expected, y, marker="|", s=130, color=settings["ink"], linewidths=1.6, zorder=3)
        for i, value in enumerate(rate):
            text = f"{value:.1f}" if np.isfinite(value) else "not run"
            # beside the bar, or beside the mark of the expected rate where that lies further out
            end = np.nanmax([0.0, value, expected[i]])
            ax.annotate(text, (end, i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=7.5, color=settings["muted"])
        ax.set_xlim(0, max(1.0, np.nanmax([0.0, *rate, *expected])) * 1.35)
        ax.set_xlabel("Doublets (%)", fontsize=8)
        _title(ax, CALLER_NAMES[caller], settings)
        _style(ax, settings, "x")
    axes[0].set_yticks(y, captures)
    axes[0].set_ylim(len(captures) - 0.4, -0.6)
    handles = [Patch(facecolor=settings["bar"], label="called"), Line2D([], [], marker="|", linestyle="", markersize=10, markeredgewidth=1.6, color=settings["ink"], label="expected for the number of cells")]
    fig.legend(handles=handles, loc="outside upper left", ncols=2, frameon=False, fontsize=8, labelcolor=settings["muted"])
    return fig


def doublet_rates_interactive(doublets, settings):
    from plotly.subplots import make_subplots

    captures, panels = _rate_panels(doublets)
    fig = make_subplots(rows=1, cols=max(1, len(panels)), shared_yaxes=True, subplot_titles=[CALLER_NAMES[c] for c in panels], horizontal_spacing=0.03)
    for col, rows in enumerate(panels.values(), start=1):
        rate, expected = ((100 * rows[c].astype(float)).round(2) for c in ("doublet_rate", "expected_rate"))
        fig.add_bar(
            y=captures, x=[None if np.isnan(v) else v for v in rate], orientation="h", marker_color=settings["bar"], showlegend=False,
            name="called", hovertemplate="%{y}: %{x}% called<extra></extra>", row=1, col=col,
        )
        fig.add_scatter(
            y=captures, x=[None if np.isnan(v) else v for v in expected], mode="markers", showlegend=False, name="expected",
            marker={"symbol": "line-ns-open", "size": 14, "color": settings["ink"], "line": {"width": 2}},
            hovertemplate="%{y}: %{x}% expected<extra></extra>", row=1, col=col,
        )
    return _interactive_look(fig, "Doublets (%)", len(captures) + 1, settings)


# ------------------------------------------------------------------------- ambient removal
def _ambient_note(row):
    """Why a capture has no removed share."""
    reason = row["skip_reason"]
    return "no ambient step recorded" if pd.isna(reason) else "not removed: " + str(reason).replace("_", " ")


def ambient(ambient_table, settings):
    """The share of the counts removed as ambient RNA in every capture, or why none was."""
    fig = _figure(8, _rows(len(ambient_table)), settings)
    ax = fig.subplots()
    share = 100 * ambient_table["fraction_removed"].to_numpy(dtype=float)
    y = np.arange(len(share))
    ax.barh(y, np.nan_to_num(share), height=0.55, color=settings["bar"])
    for i, (_, row) in enumerate(ambient_table.iterrows()):
        text = f"{share[i]:.1f}" if np.isfinite(share[i]) else _ambient_note(row)
        ax.annotate(text, (np.nan_to_num(share[i]), i), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8, color=settings["muted"])
    ax.set_yticks(y, ambient_table["capture_id"])
    ax.set_ylim(len(share) - 0.4, -0.6)
    ax.set_xlim(0, max(1.0, np.nanmax([0.0, *share])) * 1.3)
    ax.set_xlabel("Counts removed as ambient RNA (%)")
    _style(ax, settings, "x")
    return fig


def ambient_interactive(ambient_table, settings):
    import plotly.graph_objects as go

    share = (100 * ambient_table["fraction_removed"].astype(float)).round(2)
    text = [f"{m}: {v}% of the counts" if np.isfinite(v) else _ambient_note(row) for m, v, (_, row) in zip(ambient_table["method"], share, ambient_table.iterrows())]
    fig = go.Figure(go.Bar(
        y=ambient_table["capture_id"].tolist(), x=[None if np.isnan(v) else v for v in share], orientation="h", marker_color=settings["bar"],
        hovertext=text, hovertemplate="%{y}<br>%{hovertext}<extra></extra>",
    ))
    for capture, value, note in zip(ambient_table["capture_id"], share, text):
        if np.isnan(value):
            fig.add_annotation(y=capture, x=0, text=note, showarrow=False, xanchor="left")
    return _interactive_look(fig, "Counts removed as ambient RNA (%)", len(share), settings)


# ----------------------------------------------------------- preliminary embedding, clusters
def _embedding(cells, settings, points, samples):
    """A panel per sample, its cells drawn by points(axes, cells of the sample)."""
    placed = cells[cells["umap_1"].notna().to_numpy()]
    samples = _samples_drawn(cells, settings, samples)
    fig, axes = _grid(len(samples), 4, 2.6, 2.6, settings)
    for ax, s in zip(axes, samples):
        own = placed[(placed["sample"] == s).to_numpy()]
        ax.set_xticks([])
        ax.set_yticks([])
        _style(ax, settings)
        _title(ax, s, settings)
        if not len(own):
            _note(ax, "no embedding" if (cells["sample"] == s).any() else "no cells drawn", settings)
            continue
        points(ax, own)
        ax.set_xlabel("UMAP 1", fontsize=7)
        ax.set_ylabel("UMAP 2", fontsize=7)
    return fig


def embedding_state(cells, settings, samples=None):
    """The preliminary UMAP of each sample, by what became of the cell."""
    fig = _embedding(cells, settings, lambda ax, own: _scatter_states(ax, own, "umap_1", "umap_2", settings), samples)
    _legend(fig, settings["states"], settings)
    return fig


def cluster_colour(cluster, settings):
    """A cluster keeps its colour whatever else is drawn; from the 19th on they are grey and told
    apart by their label."""
    return settings["clusters"][int(cluster)] if int(cluster) < len(settings["clusters"]) else settings["further_clusters"]


def embedding_clusters(cells, settings, seed, samples=None):
    """The preliminary UMAP of each sample by cluster; the clusters of two samples are not related."""
    def points(ax, own):
        shuffled = _shuffled(own, seed)
        _scatter(ax, shuffled["umap_1"], shuffled["umap_2"], [cluster_colour(c, settings) for c in shuffled["leiden"].astype(str)], len(own))
        for cluster, rows in own.groupby(own["leiden"].astype(str), sort=True):
            ax.text(
                rows["umap_1"].median(), rows["umap_2"].median(), cluster, fontsize=8, fontweight="bold", ha="center", va="center", color=settings["ink"],
                bbox={"boxstyle": "round,pad=0.15", "facecolor": settings["surface"], "edgecolor": "none", "alpha": 0.8},
            )

    return _embedding(cells, settings, points, samples)


def _cluster_parts(rows):
    return dict(zip(STATES, (rows["cells"] - rows["failed_qc"] - rows["doublets_passing_qc"], rows["failed_qc"], rows["doublets_passing_qc"])))


def clusters(cluster_table, settings, samples=None):
    """Per sample the cells of each preliminary cluster, by what became of them: a gate that empties
    one cluster may remove a kind of cell. Without `samples` the first ones with clusters are drawn."""
    samples = list(samples) if samples is not None else panel_samples(dict.fromkeys(cluster_table["sample"]), settings)
    fig, axes = _grid(len(samples), 3, 3.4, 2.9, settings)
    for ax, s in zip(axes, samples):
        rows = cluster_table[cluster_table["sample"] == s]
        if not len(rows):
            _empty_panel(ax, s, "no clusters", settings)
            continue
        y, left = np.arange(len(rows)), np.zeros(len(rows))
        for state, cells in _cluster_parts(rows).items():
            ax.barh(y, cells, left=left, height=0.65, color=settings["states"][state], edgecolor=settings["surface"], linewidth=1)
            left += cells.to_numpy(dtype=float)
        ax.set_yticks(y, rows["cluster"].astype(str))
        ax.set_ylim(len(rows) - 0.4, -0.6)
        ax.set_xlabel("Cells", fontsize=8)
        ax.set_ylabel("Cluster", fontsize=8)
        _style(ax, settings, "x")
        _title(ax, s, settings)
    _legend(fig, settings["states"], settings)
    return fig


def clusters_interactive(cluster_table, settings):
    import plotly.graph_objects as go

    fig = go.Figure()
    axis = [cluster_table["sample"].tolist(), cluster_table["cluster"].astype(str).tolist()]
    for state, cells in _cluster_parts(cluster_table).items():
        fig.add_bar(
            x=axis, y=cells.tolist(), name=state, marker={"color": settings["states"][state], "line": {"color": settings["surface"], "width": 1}},
            hovertemplate="%{x}<br>" + state + ": %{y:,} cells<extra></extra>",
        )
    fig.update_layout(
        barmode="stack", plot_bgcolor=settings["surface"], paper_bgcolor=settings["surface"], font={"color": settings["muted"], "size": 12},
        height=420, margin={"l": 10, "r": 20, "t": 40, "b": 60}, legend={"orientation": "h", "y": 1.08, "x": 0},
    )
    fig.update_yaxes(title_text="Cells", gridcolor=settings["grid"])
    return fig
