# -*- coding: utf-8 -*-
"""
Created on Wed Nov 23 21:08:37 2022

@author: Philipp

All plot functions return the figure. With show=False the figure is only
created (e.g. to save it) and has to be closed by the caller.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator


PIE_COLORS = [(0.6313725490196078, 0.788235294117647, 0.9568627450980393),
              (1.0, 0.7058823529411765, 0.5098039215686274),
              (0.5529411764705883, 0.8980392156862745, 0.6313725490196078),
              (1.0, 0.996078431372549, 0.6392156862745098)]


def _new_figure(name, show, **kwargs):
    """ A window with the same name is reused and cleared. Figures which are
    not shown are unnamed, so that they never replace an open window. """
    if show:
        return plt.figure(name, clear=True, **kwargs)
    return plt.figure(**kwargs)


def create_cleavage_site_plot(df, show=True, name="Cleavage Sites"):
    df_min = df.min().min()
    df_max = df.max().max()
    df_mean = int((df_max - df_min) / 2)

    fig = _new_figure(name, show)
    # Placing the plots in the plane
    ax1 = plt.subplot2grid((2, 2), (0, 0), fig=fig)
    ax2 = plt.subplot2grid((2, 2), (1, 1), fig=fig)
    ax3 = plt.subplot2grid((2, 2), (1, 0), fig=fig)

    ax1 = sns.barplot(x=list(df.columns), y=list(df.sum()), ax=ax1, color="grey")
    ax1.set(xticklabels=[])
    ax1.tick_params(bottom=False)
    ax1.set_yticks([0,max(list(df.sum()))])
    ax1.set_yticklabels(["", max(list(df.sum()))])
    ax1.set_ylabel("Count")

    ax2 = sns.barplot(y=list(df.columns), x=list(df.sum(axis=1)), ax=ax2,
                      orient = 'h', color="grey")
    ax2.set(yticklabels=[])
    ax2.tick_params(left=False)
    ax2.set_xlabel("Count")

    ax2.set_xticks([0,max(list(df.sum(axis=1)))])
    ax2.set_xticklabels(["",max(list(df.sum(axis=1)))])

    ax3 = sns.heatmap(df, cmap="terrain_r",  cbar=True, xticklabels=True,
                      yticklabels=True, ax=ax3,
                      cbar_kws={"shrink": 0.5, "aspect": 5,
                                "ticks":[0, df_mean, df_max],
                                "label":"Count"})
    ax3.tick_params(axis='x', rotation=0)
    ax3.set_xlabel(r"X|$\bf{X'}$")
    ax3.set_ylabel(r"$\bf{X}$|X'")

    # Drawing the frame
    for _, spine in ax3.spines.items():
        spine.set_visible(True)
        spine.set_linewidth(1)

    #% start: layout generated with pylustrator
    colorbar = {ax.get_label(): ax for ax in fig.axes}["<colorbar>"]
    colorbar.set_facecolor("#ffffffff")
    colorbar.set_position([0.737941, 0.762853, 0.022157, 0.147638])
    ax1.set_position([0.230218, 0.755994, 0.476001, 0.160053])
    ax1.yaxis.labelpad = -16.796539
    ax1.get_yaxis().get_label().set(position=(263.4382934051522,
        0.5), text='Count', ha='center', va='bottom', fontsize=12.0, rotation=90.0)
    ax2.set_position([0.718318, 0.178629, 0.143573, 0.561219])
    ax2.xaxis.labelpad = -14.717445
    ax2.get_xaxis().get_label().set(position=(0.5000000000000009,
        150.86593315690865), text='Count', ha='center', va='top', fontsize=12.0)
    ax3.set_position([0.230218, 0.178629, 0.476001, 0.561219])
    ax3.get_xaxis().get_label().set(position=(0.5,
        104.56441090866511), text="X|$\\bf{X'}$", ha='center', va='top', fontsize=14.0)
    ax3.get_yaxis().get_label().set(position=(216.0852489086651,
        0.5), text="$\\bf{X}$|X'", ha='center', va='bottom', fontsize=14.0, rotation=90.0)
    #% end: layout generated with pylustrator

    if show: plt.show()
    return fig



def create_histogram_missed_cleavages(missed_cleavages_list, show=True):
    fig = _new_figure("Missed Cleavages", show)
    ax = fig.add_subplot()
    # one bin per integer value: edges min-0.5 ... max+0.5, so that the
    # largest value gets its own bar (the last numpy bin is closed)
    b = [i - 0.5 for i in range(min(missed_cleavages_list),
                                max(missed_cleavages_list) + 2)]
    ax.hist(x=missed_cleavages_list, bins=b, color='#0504aa', alpha=0.7,
            rwidth=0.85)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel('#Missed Cleavages')
    ax.set_ylabel('#Middle-Down Peptides')
    if show: plt.show()
    return fig



def _visualize_proteoforms_in_console(ll, protein_sequence):
    print(0, len(protein_sequence), protein_sequence, "", sep="\t")
    for start_pos, end_pos, seq, npsms in ll:
        print(start_pos, end_pos, "." * start_pos + seq +
              "." * (len(protein_sequence) - end_pos), npsms, sep="\t")


def subsequence_visualization(ll, protein_sequence, protein_accession,
                              cleavage_residues=("D", "E"), show=True):
    """ ll: [[start, end, sequence, #prsms], ...] """
    aas = list(cleavage_residues)
    fig = _new_figure(protein_accession, show, dpi=120)
    ax = fig.add_subplot()

    ll = sorted(ll)
    _visualize_proteoforms_in_console(ll, protein_sequence)

    # check if full, semi or non-enzyme specific
    colors = []
    for start, end, seq, _ in ll:
        n_term = start in (0, 1) or protein_sequence[start-1] in aas
        c_term = end == len(protein_sequence) or seq[-1] in aas
        if n_term and c_term: colors.append("black")
        elif n_term: colors.append("orange")
        elif c_term: colors.append("red")
        else: colors.append("blue")

    ax.barh(y=[i + 1 for i in range(len(ll))], width=[l[1] - l[0] for l in ll],
            left=[l[0] for l in ll], color=colors)
    ax.set_xlabel("AA Position", fontsize=14)
    ax.set_ylabel("Peptides", fontsize=14)
    ax.set_title(protein_accession, fontsize=14)
    ax.set_xlim([0, len(protein_sequence)])
    ax.set_ylim([0.5, len(ll) + 0.5])
    ax.tick_params(labelsize=12)
    ax.locator_params(axis="both", integer=True, tight=True)
    legend_entries = [("black", "Full-specific"),
                      ("orange", "Semi-specific (N-term)"),
                      ("red", "Semi-specific (C-term)"),
                      ("blue", "Un-specific")]
    handles = [Patch(color=c, label=l) for c, l in legend_entries if c in colors]
    ax.legend(handles=handles, fontsize=9, loc="best")
    fig.tight_layout()
    if show: plt.show()
    return fig



def _pie_chart(name, labels, numbers, explode, show):
    fig = _new_figure(name, show, figsize=(8,8))
    ax = fig.add_subplot()

    def label(pct):
        absolute = int(round(pct/100.*np.sum(numbers),0))
        return "{} \n ({:.1f}%)".format(absolute, pct)

    ax.pie(x=numbers, labels=labels, autopct=label,
           textprops={'fontsize': 14}, colors=PIE_COLORS, startangle=90,
           wedgeprops={"linewidth": 1, "edgecolor": "black", 'antialiased': True},
           explode=explode)
    if show: plt.show()
    return fig


def truncations_pi_chart(numbers, show=True):
    """ numbers = [N- and C-term, N-term, C-term truncated, Full length] """
    return _pie_chart("Peptide Types", ["Internal", "C-term", "N-term", "Full length"],
                      numbers, [0, 0, 0, 0.12], show)


def protease_specificity_pi_chart(d, show=True):
    return _pie_chart("Protease Specificity", list(d.keys()), list(d.values()),
                      [0.0, 0.12, 0], show)



def plot_methionin_cleaveage(d, show=True):
    """ d = {amino acid after Met: ratio of cleaved Met} """
    aa_radius = {"A": 0.77, "C": 1.22, "D": 1.43, "E": 1.77, "F": 1.90,
                 "G": 0.00, "H": 1.78, "I": 1.56, "K": 2.08, "L": 1.54,
                 "M": 1.80, "N": 1.45, "P": 1.25, "Q": 1.75, "R": 2.38,
                 "S": 1.08, "T": 1.24, "V": 1.29, "W": 2.21, "Y":2.13}
    all_aa = sorted(d.keys())
    fig = _new_figure("N-terminal Methionine Excision", show)
    ax = fig.add_subplot()
    ax.scatter([aa_radius[aa] for aa in all_aa], [d[aa] for aa in all_aa],
               color="black")
    ax.set_yticks([0,0.25,0.50,0.75,1.00])
    ax.set_yticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.tick_params(labelsize=11)
    ax.set_title("Start-Methionine Cleavage", fontsize=13)
    ax.set_xlabel("AA Radius / Å",  fontsize=13)
    ax.set_ylabel("Methionine Excision",  fontsize=13)
    if show: plt.show()
    return fig


def plot_methionin_cleavaege_absolut(d, show=True):
    """ d = {amino acid after Met: [#cleaved, #not cleaved]} """
    df = pd.DataFrame.from_dict(d, orient="index", columns=["Met cleaved", "Met not-cleaved"])
    fig = _new_figure("N-terminal Methionine Excision (Count)", show)
    ax = fig.add_subplot()
    df.plot.bar(color=["red", "black"], ax=ax)
    ax.set_title("Start-Methionine Cleavage", fontsize=13)
    ax.set_xlabel("Amino acids",  fontsize=13)
    ax.set_ylabel("Count", fontsize=13)
    ax.tick_params(labelsize=11)
    ax.tick_params(axis="x", rotation=0)
    if show: plt.show()
    return fig
