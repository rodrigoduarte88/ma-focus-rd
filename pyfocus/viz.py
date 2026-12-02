import glob
import logging
import os
import sys

import matplotlib

matplotlib.use("Agg")  # forces matplotlib to not launch X11 window
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pyfocus as pf

from scipy import stats
from matplotlib import font_manager
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon
from matplotlib.textpath import TextToPath

__all__ = ["focus_plot", "plot_style"]

# Size settings. Text is TEXT_SCALE x matplotlib's default sizes; dots are DOT_SCALE x the diameters the
# original FOCUS legend used. Change these two numbers to rescale every FOCUS plot.
TEXT_SCALE = 1.2
DOT_SCALE = 1.4

# PIP bins: upper edges, legend labels, fill colours and dot diameters (points, before DOT_SCALE)
PIP_EDGES = [0.2, 0.4, 0.6, 0.8]
PIP_LABELS = ["[0.0, 0.2)", "[0.2, 0.4)", "[0.4, 0.6)", "[0.6, 0.8)", "[0.8, 1.0]"]
PIP_COLORS = ["#e4f1fe", "#bdd7e7", "#6baed6", "#3182bd", "#08519c"]
PIP_DIAMETERS = [2, 4, 8, 10, 12]

# Font: Arial if installed, else Liberation Sans (same letter widths as Arial), else matplotlib's own DejaVu Sans
FONT_PREFERENCE = ["Arial", "Liberation Sans", "DejaVu Sans"]

# Tissue tiles: tissues matching --plot-highlight in orange, all others grey; every tile carries the tissue's number
TILE_HIGHLIGHT = "#f47230"
TILE_OTHER = "#e3e3e3"
# The PIP-by-tissue panel shows every tissue in the database up to this many; above it, only the region's tissues
MAX_TISSUE_ROWS = 12

_font = None
_rc = None


def _fs(size):
    """Font size in points, scaled by TEXT_SCALE."""
    return size * TEXT_SCALE


def _plot_rc():
    """
    Matplotlib settings for FOCUS plots: Arial (or the closest font available) for all text, including the
    axis-label maths. Worked out once; applied only inside plot_style(), so other plots keep their own settings.

    :return: dict of rcParams
    """
    global _font, _rc
    if _rc is not None:
        return _rc

    # fonts installed into the conda env (e.g. mamba install -c conda-forge mscorefonts) are not always on
    # matplotlib's search path, so register any Arial files found there
    for folder in {os.path.join(sys.prefix, "fonts"), os.path.join(sys.prefix, "share", "fonts")}:
        for path in glob.glob(os.path.join(folder, "**", "*.[tT][tT][fF]"), recursive=True):
            if os.path.basename(path).lower().startswith("arial"):
                try:
                    font_manager.fontManager.addfont(path)
                except Exception:
                    pass

    available = {f.name for f in font_manager.fontManager.ttflist}
    _font = next((f for f in FONT_PREFERENCE if f in available), "DejaVu Sans")
    if _font != "Arial":
        logging.getLogger(pf.LOG).warning(f"Arial not found; FOCUS plots use {_font}. "
                                          "To use Arial: mamba install -c conda-forge mscorefonts")

    # font names rather than 'sans-serif', so text keeps the font even if drawn again outside plot_style()
    rc = {"font.family": [_font, "DejaVu Sans"], "font.sans-serif": [_font, "DejaVu Sans"]}
    if _font == "DejaVu Sans":
        rc["mathtext.fontset"] = "dejavusans"
    else:
        rc.update({"mathtext.fontset": "custom", "mathtext.rm": _font, "mathtext.it": f"{_font}:italic",
                   "mathtext.bf": f"{_font}:bold"})
    _rc = rc
    return _rc


def plot_style():
    """
    Context manager with the FOCUS plot fonts. focus_plot builds its figures inside it; save them inside it too
    (as the focus command does) so the axis-label maths also stays in the plot font.

    :return: context manager (matplotlib.rc_context)
    """
    return mpl.rc_context(_plot_rc())


def _gene_keys(df):
    """
    One key per gene for grouping models: the Ensembl ID, or the ID plus the gene name for an ID that two models
    share within one panel (two different genes given one ID, possible when IDs were looked up with mygene).

    :param df: pandas.DataFrame with ens_gene_id and, when available, mol_name, tissue and ref_name
    :return: numpy.ndarray of str, one key per row
    """
    ids = df["ens_gene_id"].astype(str).values
    panel_cols = [c for c in ("tissue", "ref_name") if c in df.columns]
    if not panel_cols or "mol_name" not in df.columns:
        return ids
    shared = set(ids[df.duplicated(["ens_gene_id"] + panel_cols, keep=False).values])
    return np.array([f"{i}|{n}" if i in shared else i for i, n in zip(ids, df["mol_name"].astype(str).values)])


def _panel_names(pairs):
    """
    (tissue, ref_name) pairs -> panel name: the tissue, with the reference panel name added only when two panels
    share a tissue name (e.g. two whole-blood studies in one database).
    """
    shared = {t for t, _ in pairs if len({r for u, r in pairs if u == t}) > 1}
    return {(t, r): f"{t} ({r})" if t in shared else t for t, r in pairs}


def _pip_style(pip):
    """Scatter size (points^2) and fill colour for one PIP (NaN goes to the top bin, as in the original code)."""
    b = int(np.searchsorted(PIP_EDGES, pip, side="right"))
    return (PIP_DIAMETERS[b] * DOT_SCALE) ** 2, PIP_COLORS[b]


def _pip_handles():
    """Legend entries for the PIP bins (marker sizes are diameters, matching the scatter areas)."""
    return [Line2D([0], [0], marker="o", linestyle="none", label=label, markerfacecolor=color,
                   markeredgecolor="black", markeredgewidth=0.6, markersize=diameter * DOT_SCALE)
            for label, color, diameter in zip(PIP_LABELS, PIP_COLORS, PIP_DIAMETERS)]


def _ink(hex_color):
    """Black or white text, whichever reads better on the tile colour."""
    r, g, b = [int(hex_color[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    return "#1a1a1a" if 0.2126 * r + 0.7152 * g + 0.0722 * b > 0.45 else "white"


def _text_width(text, size, weight="normal"):
    """Width in inches of one line of text in the plot font."""
    prop = font_manager.FontProperties(size=size, weight=weight)
    return TextToPath().get_text_width_height_descent(str(text), prop, ismath=False)[0] / 72


def _tissue_label(tissue):
    """'skin_sun_exposed_lower_leg' -> 'Skin sun exposed lower leg'."""
    text = str(tissue).replace("_", " ")
    return text[:1].upper() + text[1:]


def _tile(ax, xc, yc, w, h, number, color, aspect):
    """
    Numbered, rounded tile centred on (xc, yc) in data units.

    :param aspect: (data units per inch along y) / (data units per inch along x), so the corners stay round
    """
    ax.add_patch(FancyBboxPatch((xc - w / 2, yc - h / 2), w, h, boxstyle=f"round,pad=0,rounding_size={0.18 * w}",
                                fc=color, ec="none", mutation_aspect=aspect, clip_on=False))
    ax.text(xc, yc, str(number), ha="center", va="center", fontsize=_fs(7.5), fontweight="bold",
            color=_ink(color), clip_on=False)


def make_scatter(ax, twas_df, idx=0, names=None):
    """
    Plot TWAS -log10(p) for each model, with dot size and colour by PIP (the PIP legend is drawn by focus_plot).

    :param ax: matplotlib Axes to draw on
    :param twas_df: pandas.DataFrame containing at least p-values and PIPs, in plotting order
    :param idx: int indicator for the number of population (first plot is 0)
    :param names: list of gene names to label the x-axis with, or None to leave it unlabelled

    :return: None
    """
    n_rows = len(twas_df.index)
    x_values = np.arange(n_rows)
    y_values = twas_df[f"twas_p_pop{idx + 1}"].values.astype(float)

    styles = [_pip_style(p) for p in twas_df[f"pips_pop{idx + 1}"].values.astype(float)]
    # scatter sizes are areas (points^2); legend marker sizes are diameters, so both use the same diameters
    ax.scatter(x=x_values, y=y_values, s=[s for s, _ in styles], c=[c for _, c in styles],
               edgecolors="black", linewidths=0.6, zorder=3)

    # gene names go under the tissue strip, or here when there is no strip (one panel in the database)
    ax.set_xticks(x_values)
    if names is None:
        ax.set_xticklabels([])
    else:
        ax.set_xticklabels([str(g) for g in names], rotation="vertical", fontsize=_fs(10))
    ax.set_xlim(-0.5, n_rows - 0.5)
    ymax = np.nanmax(y_values) if np.any(np.isfinite(y_values)) else 1.0
    ax.set_ylim(0, ymax * 1.12 + 0.1)
    ax.tick_params(axis="y", labelsize=_fs(10))
    ax.set_ylabel(r"TWAS $-\log_{10}(p)$", fontsize=_fs(14))

    # drop right/top axis bars
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)

    return


def tissue_strip(ax, twas_df, number, color, width_in, height_in):
    """
    One numbered tile per model, under its dot, showing the model's panel (tissue); gene names below the tiles.

    :param ax: matplotlib Axes spanning the same x-range as the scatter
    :param twas_df: pandas.DataFrame of models in plotting order, with a _panel column
    :param number: dict panel -> panel number
    :param color: dict panel -> tile colour
    :param width_in: float width of the axes in inches
    :param height_in: float height of the axes in inches

    :return: None
    """
    n_rows = len(twas_df.index)
    ax.set_xlim(-0.5, n_rows - 0.5)
    ax.set_ylim(0, 1)
    x_per_in, y_per_in = n_rows / width_in, 1 / height_in
    w, h = min(0.85, 0.19 * x_per_in), 0.22 * y_per_in  # tile about 0.19 x 0.22 inches
    for x, panel in enumerate(twas_df["_panel"].values):
        _tile(ax, x, 0.5, w, h, number[panel], color[panel], y_per_in / x_per_in)

    ax.set_xticks(np.arange(n_rows))
    ax.set_xticklabels([str(g) for g in twas_df["mol_name"].values], rotation="vertical", fontsize=_fs(10))
    ax.set_yticks([])
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.patch.set_alpha(0)

    return


def tissue_grid(ax, ax_key, ax_names, twas_df, idx, rows, number, color, key_w, height_in):
    """
    PIP of every model, one row per panel (tissue) and one column per gene, plus the gene PIP (any tissue) underneath.

    :param ax: matplotlib Axes for the grid
    :param ax_key: matplotlib Axes to the left of the grid for the tissue names and tiles (x-axis in inches)
    :param ax_names: matplotlib Axes under the grid for the gene names
    :param twas_df: pandas.DataFrame of models in plotting order, with _panel and _gene columns
    :param idx: int indicator for the number of population (first plot is 0)
    :param rows: list of panels to show, top to bottom
    :param number: dict panel -> panel number
    :param color: dict panel -> tile colour
    :param key_w: float width of ax_key in inches
    :param height_in: float height of the grid in inches

    :return: None
    """
    pop = f"pop{idx + 1}"
    first = twas_df.drop_duplicates("_gene")
    column = {g: k for k, g in enumerate(first["_gene"].values)}
    n_genes = len(column)
    row_y = {t: len(rows) - 1 - k for k, t in enumerate(rows)}
    has_gene_pip = f"gene_pip_{pop}" in twas_df.columns
    y_gene = -1.5
    ylim = (y_gene - 0.6 if has_gene_pip else -0.6, len(rows) - 0.4)

    for y in list(row_y.values()) + ([y_gene] if has_gene_pip else []):
        ax.axhline(y, color="#ececec", lw=0.8, zorder=0)
    for panel, gene, pip in zip(twas_df["_panel"].values, twas_df["_gene"].values,
                                twas_df[f"pips_{pop}"].values.astype(float)):
        if panel in row_y:
            s, c = _pip_style(pip)
            ax.scatter(column[gene], row_y[panel], s=s, c=c, edgecolors="black", linewidths=0.6, zorder=3)
    if has_gene_pip:
        ax.axhline(-0.75, color="#9a9a9a", lw=0.8, zorder=0)
        for gene, pip in zip(first["_gene"].values, first[f"gene_pip_{pop}"].values.astype(float)):
            s, c = _pip_style(pip)
            ax.scatter(column[gene], y_gene, s=s, c=c, edgecolors="black", linewidths=0.6, zorder=3)

    ax.set_xlim(-0.6, n_genes - 0.4)
    ax.set_ylim(*ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("PIP by tissue", fontsize=_fs(12), pad=8)

    # tissue names with their numbered tiles (the key for the strip under the scatter)
    ax_key.set_xlim(0, key_w)
    ax_key.set_ylim(*ylim)
    y_per_in = (ylim[1] - ylim[0]) / height_in
    for panel, y in row_y.items():
        _tile(ax_key, key_w - 0.25, y, 0.19, 0.22 * y_per_in, number[panel], color[panel], y_per_in)
        ax_key.text(key_w - 0.45, y, _tissue_label(panel), ha="right", va="center", fontsize=_fs(10))
    if has_gene_pip:
        ax_key.text(key_w - 0.45, y_gene, "Gene (any tissue)", ha="right", va="center", fontsize=_fs(10),
                    fontweight="bold")
    ax_key.axis("off")

    ax_names.set_xlim(-0.6, n_genes - 0.4)
    ax_names.set_xticks(np.arange(n_genes))
    ax_names.set_xticklabels([str(g) for g in first["mol_name"].values], rotation="vertical", fontsize=_fs(10))
    ax_names.set_yticks([])
    ax_names.tick_params(length=0)
    for spine in ax_names.spines.values():
        spine.set_visible(False)
    ax_names.patch.set_alpha(0)

    return


def heatmap(ax, cax, wcor):
    """
    Draw the correlation of predicted expression as a downward triangle under the genes, each cell centred
    between the two genes it compares, with the colour bar to the right.

    :param ax: matplotlib Axes for the triangle (x-axis in gene positions, as in the scatter above it)
    :param cax: matplotlib Axes for the colour bar
    :param wcor: numpy.ndarray matrix of sample correlation structure for predicted expression

    :return: None
    """
    n_genes = wcor.shape[0]
    cells = []
    values = []
    for i in range(n_genes):
        for j in range(i + 1, n_genes):
            cx, cy = (i + j) / 2, -(j - i) / 2
            cells.append(Polygon([(cx - 0.5, cy), (cx, cy + 0.5), (cx + 0.5, cy), (cx, cy - 0.5)], closed=True))
            values.append(wcor[i, j])

    norm = mpl.colors.Normalize(vmin=-1, vmax=1)
    # edges in the cell colour close the hairline gaps that can show between cells
    collection = PatchCollection(cells, cmap="RdBu_r", norm=norm, edgecolor="face", linewidth=0.3)
    collection.set_array(np.array(values))
    # very large regions: draw the triangle as an image to keep the plot quick to render
    collection.set_rasterized(n_genes > 150)
    ax.add_collection(collection)
    ax.set_xlim(-0.5, n_genes - 0.5)
    ax.set_ylim(-n_genes / 2, 0)
    ax.axis("off")

    mappable = mpl.cm.ScalarMappable(norm=norm, cmap="RdBu_r")
    mappable.set_array([])
    colorbar = ax.figure.colorbar(mappable, cax=cax, ticks=[-1, -.50, 0, .50, 1])
    colorbar.ax.tick_params(labelsize=_fs(10))
    colorbar.set_label("Correlation of\npredicted expression", fontsize=_fs(10))
    colorbar.outline.set_visible(False)

    return


def focus_plot(wcor, twas_df, tissue_order=None, highlight=None, build=None):
    """
    Plot TWAS results and fine-mapping for one region: on the left every model (dots), its tissue (numbered tiles)
    and the correlation of predicted expression (triangle); on the right the PIPs by tissue and gene. With a single
    panel in the database, the tiles and the right-hand panel are left out.

    :param wcor: list (one per population) of numpy.ndarray correlation matrices of predicted expression
    :param twas_df: pandas.DataFrame containing at least zscores, PIPs, tissues and gene-names
    :param tissue_order: list of (tissue, ref_name) panels, or of tissue names, in database order, which sets each
        panel's number (default: alphabetical)
    :param highlight: str or None; tissues whose name contains it (case-insensitive) get orange tiles
    :param build: str or None genome build of the region coordinates (e.g. 'GRCh37'), shown in the title

    :return: list (one per population) of lists holding the matplotlib.figure.Figure
    """
    # the plot fonts apply while the figures are built, not to the rest of the session
    with plot_style():
        return _build_plots(wcor, twas_df, tissue_order, highlight, build)


def _build_plots(wcor, twas_df, tissue_order, highlight, build):
    """focus_plot's figures; see focus_plot for the parameters."""
    # filter out the null model
    twas_df = twas_df[twas_df["ens_gene_id"] != "NULL.MODEL"].copy()
    block = twas_df.iloc[0]["block"]
    n_twasz = np.sum(twas_df.columns.str.contains("twas_z"))
    n_models = len(twas_df.index)
    twas_df["_gene"] = _gene_keys(twas_df)
    n_genes = twas_df["_gene"].nunique()

    # panel numbers follow the database order, so a number means the same panel in every plot
    tissues = twas_df["tissue"].astype(str).values
    refs = twas_df["ref_name"].astype(str).values if "ref_name" in twas_df.columns else np.full(n_models, "")
    pairs_here = list(dict.fromkeys(zip(tissues, refs)))
    if tissue_order is None:
        db_pairs = sorted(pairs_here)
    else:
        db_pairs = []
        for item in tissue_order:
            if isinstance(item, (tuple, list)):
                db_pairs.append((str(item[0]), str(item[1])))
            else:  # a tissue name alone stands for every panel of that tissue
                db_pairs += [p for p in pairs_here if p[0] == str(item)] or [(str(item), "")]
    db_pairs = list(dict.fromkeys(db_pairs + pairs_here))
    panel_of = _panel_names(db_pairs)
    twas_df["_panel"] = [panel_of[p] for p in zip(tissues, refs)]
    order = [panel_of[p] for p in db_pairs]
    number = {name: k + 1 for k, name in enumerate(order)}
    panels_here = set(twas_df["_panel"])
    rows = order if len(order) <= MAX_TISSUE_ROWS else [name for name in order if name in panels_here]
    match = str(highlight).lower() if highlight else None
    color = {panel_of[p]: TILE_HIGHLIGHT if match and match in p[0].lower() else TILE_OTHER for p in db_pairs}
    # one panel in the database (single-tissue analysis): no tiles and no PIP-by-tissue panel, which would add nothing
    multi = len(order) > 1

    # layout in inches: left, the models (one column each, so names never overlap) over the triangle; right, the
    # PIP-by-tissue panel level with the scatter; the shared PIP legend on the far right
    left, mid, right_gap, legend_w = 1.1, 0.6, 0.35, 1.9
    bottom, gap = 0.3, 0.15
    strip_h = 0.3 if multi else 0.0
    top = 1.15 if n_twasz > 1 else 0.9  # room for the population title only when there is more than one population
    # panels grow with the number of models/genes; the minimums keep regions with one or two genes narrow
    plot_w = max(1.6, 0.19 * TEXT_SCALE * n_models)
    grid_w = max(0.9, 0.30 * TEXT_SCALE * n_genes) if multi else 0.0
    scatter_h = max(3.2, 0.3 * (len(rows) + 1.6))
    # tissue names, measured in the plot font, plus room for the tiles
    key_w = (max([_text_width(_tissue_label(t), _fs(10)) for t in rows] +
                 [_text_width("Gene (any tissue)", _fs(10), "bold")]) + 0.65) if multi else 0.0
    # room for the vertical gene names: the longest name, measured in the plot font
    label_h = max(_text_width(g, _fs(10)) for g in twas_df["mol_name"].astype(str).values) + 0.3
    tri_h = min(plot_w / 2, 5.0)  # triangle as deep as half its width (square cells), up to 5 inches
    heat_h = max(tri_h, 1.8) if n_models > 1 else 0.0  # at least 1.8 inches so the colour bar stays readable
    fig_w = left + plot_w + mid + key_w + grid_w + right_gap + legend_w
    fig_h = top + scatter_h + strip_h + label_h + gap + heat_h + bottom
    y_names = bottom + heat_h + gap
    y_strip = y_names + label_h
    y_scatter = y_strip + strip_h
    x_key = left + plot_w + mid
    x_grid = x_key + key_w

    all_plot = [None] * n_twasz
    for i in range(n_twasz):
        # chi2.logsf gives the natural log of p; divide by log(10) for -log10(p)
        twas_df[f"twas_p_pop{i+1}"] = -1 * stats.chi2.logsf(twas_df[f"twas_z_pop{i+1}"].values.astype(float) ** 2, 1) / np.log(10)

        fig = plt.figure(figsize=(fig_w, fig_h))

        def axes(x, y, w, h):
            return fig.add_axes([x / fig_w, y / fig_h, w / fig_w, h / fig_h])

        ax_scatter = axes(left, y_scatter, plot_w, scatter_h)
        make_scatter(ax_scatter, twas_df, idx=i, names=None if multi else twas_df["mol_name"].values)
        if n_twasz > 1:
            ax_scatter.set_title(f"{pf.num_convert(i+1)} Population", fontsize=_fs(13), pad=12)
        if multi:
            tissue_strip(axes(left, y_strip, plot_w, strip_h), twas_df, number, color, plot_w, strip_h)

        if n_models > 1:
            ax_heat = axes(left, bottom + heat_h - tri_h, plot_w, tri_h)
            cax = axes(left + plot_w + 0.35, bottom + 0.15 * heat_h, 0.18, 0.7 * heat_h)
            heatmap(ax_heat, cax, wcor[i])

        if multi:
            tissue_grid(axes(x_grid, y_scatter, grid_w, scatter_h), axes(x_key, y_scatter, key_w, scatter_h),
                        axes(x_grid, y_strip, grid_w, strip_h), twas_df, i, rows, number, color, key_w, scatter_h)

        fig.legend(handles=_pip_handles(), title="PIP", loc="center left",
                   bbox_to_anchor=((x_grid + grid_w + right_gap) / fig_w, (y_scatter + scatter_h / 2) / fig_h),
                   frameon=False, borderaxespad=0, labelspacing=0.9, fontsize=_fs(10), title_fontsize=_fs(10))
        title = f"Genomic region: {block}" + (f" ({build})" if build else "")
        fig.suptitle(title, fontsize=_fs(14), y=1 - 0.3 / fig_h)

        plt.close(fig)
        all_plot[i] = [fig]

    return all_plot
