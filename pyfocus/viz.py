import matplotlib

matplotlib.use("Agg")  # forces matplotlib to not launch X11 window
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pyfocus as pf

from scipy import stats
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon

__all__ = ["focus_plot"]

# Size settings. Text is TEXT_SCALE x matplotlib's default sizes; dots are DOT_SCALE x the diameters the
# original FOCUS legend used. Change these two numbers to rescale every FOCUS plot.
TEXT_SCALE = 1.2
DOT_SCALE = 1.4

# PIP bins: upper edges, legend labels, fill colours and dot diameters (points, before DOT_SCALE)
PIP_EDGES = [0.2, 0.4, 0.6, 0.8]
PIP_LABELS = ["[0.0, 0.2)", "[0.2, 0.4)", "[0.4, 0.6)", "[0.6, 0.8)", "[0.8, 1.0]"]
PIP_COLORS = ["#e4f1fe", "#bdd7e7", "#6baed6", "#3182bd", "#08519c"]
PIP_DIAMETERS = [2, 4, 8, 10, 12]


def _fs(size):
    """Font size in points, scaled by TEXT_SCALE."""
    return size * TEXT_SCALE


def make_scatter(ax, twas_df, idx=0):
    """
    Plot TWAS -log10(p) for each gene, with dot size and colour by PIP and the PIP legend to the right.

    :param ax: matplotlib Axes to draw on
    :param twas_df: pandas.DataFrame containing at least p-values, PIPs and gene-names, in plotting order
    :param idx: int indicator for the number of population (first plot is 0)

    :return: None
    """
    n_rows = len(twas_df.index)
    x_values = np.arange(n_rows)
    y_values = twas_df[f"twas_p_pop{idx + 1}"].values.astype(float)

    # PIP bin for each gene (NaN goes to the top bin, as in the original code)
    pips = twas_df[f"pips_pop{idx + 1}"].values.astype(float)
    bins = np.searchsorted(PIP_EDGES, pips, side="right")
    diameters = np.array(PIP_DIAMETERS, dtype=float)[bins] * DOT_SCALE
    colors = np.array(PIP_COLORS)[bins]

    # scatter sizes are areas (points^2); legend marker sizes are diameters, so both use the same diameters
    ax.scatter(x=x_values, y=y_values, s=diameters ** 2, c=colors, edgecolors="black", linewidths=0.6, zorder=3)

    legend_elements = [Line2D([0], [0], marker="o", linestyle="none", label=label,
                              markerfacecolor=color, markeredgecolor="black", markeredgewidth=0.6,
                              markersize=diameter * DOT_SCALE)
                       for label, color, diameter in zip(PIP_LABELS, PIP_COLORS, PIP_DIAMETERS)]
    ax.legend(handles=legend_elements, title="PIP", loc="center left", bbox_to_anchor=(1.02, 0.5),
              frameon=False, borderaxespad=0, labelspacing=0.9, fontsize=_fs(10), title_fontsize=_fs(10))

    ax.set_xticks(x_values)
    ax.set_xticklabels([str(g) for g in twas_df["mol_name"].values], rotation="vertical", fontsize=_fs(10))
    ax.set_xlim(-0.5, n_rows - 0.5)
    ymax = np.nanmax(y_values) if np.any(np.isfinite(y_values)) else 1.0
    ax.set_ylim(0, ymax * 1.12 + 0.1)
    ax.tick_params(axis="y", labelsize=_fs(10))
    ax.set_ylabel(r"TWAS $-\log_{10}(p)$", fontsize=_fs(14))

    # drop right/top axis bars
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)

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
    collection = PatchCollection(cells, cmap="RdBu_r", norm=norm, edgecolor="none", linewidth=0)
    collection.set_array(np.array(values))
    # very large regions: store the triangle as an image inside the PDF to keep the file small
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


def focus_plot(wcor, twas_df):
    """
    Plot zscores and local correlation structure for TWAS fine-mapping.

    :param twas_df: pandas.DataFrame containing at least zscores and gene-names
    :param wcor: numpy.ndarray matrix of sample correlation structure for predicted expression

    :return: list (one per population) of lists holding the matplotlib.figure.Figure
    """

    # filter out the null model
    twas_df = twas_df[twas_df["ens_gene_id"] != "NULL.MODEL"].copy()
    block = twas_df.iloc[0]["block"]
    n_twasz = np.sum(twas_df.columns.str.contains("twas_z"))
    n_genes = len(twas_df.index)
    longest_name = max(len(str(g)) for g in twas_df["mol_name"].values)

    # layout in inches: one column per gene (so names never overlap), legend and colour bar in the right margin,
    # and the triangle as deep as half its width (square cells) up to 5 inches
    left, right, bottom, gap = 1.1, 2.4, 0.3, 0.15
    top = 1.0 if n_twasz > 1 else 0.7  # room for the population title only when there is more than one population
    plot_w = max(4.5, 0.19 * TEXT_SCALE * n_genes)
    scatter_h = 3.2
    label_h = 0.085 * TEXT_SCALE * longest_name + 0.3
    heat_h = min(plot_w / 2, 5.0) if n_genes > 1 else 0.0
    fig_w = left + plot_w + right
    fig_h = top + scatter_h + label_h + gap + heat_h + bottom

    all_plot = [None] * n_twasz
    for i in range(n_twasz):
        # chi2.logsf gives the natural log of p; divide by log(10) for -log10(p)
        twas_df[f"twas_p_pop{i+1}"] = -1 * stats.chi2.logsf(twas_df[f"twas_z_pop{i+1}"].values.astype(float) ** 2, 1) / np.log(10)

        fig = plt.figure(figsize=(fig_w, fig_h))
        ax_scatter = fig.add_axes([left / fig_w, (bottom + heat_h + gap + label_h) / fig_h, plot_w / fig_w, scatter_h / fig_h])
        make_scatter(ax_scatter, twas_df, idx=i)
        if n_twasz > 1:
            ax_scatter.set_title(f"{pf.num_convert(i+1)} Population", fontsize=_fs(13), pad=12)
        fig.suptitle(f"Genomic Region: {block}", fontsize=_fs(14), y=1 - 0.3 / fig_h)

        if n_genes > 1:
            ax_heat = fig.add_axes([left / fig_w, bottom / fig_h, plot_w / fig_w, heat_h / fig_h])
            cax = fig.add_axes([(left + plot_w + 0.35) / fig_w, (bottom + 0.15 * heat_h) / fig_h, 0.18 / fig_w, 0.7 * heat_h / fig_h])
            heatmap(ax_heat, cax, wcor[i])

        plt.close(fig)
        all_plot[i] = [fig]

    return all_plot
