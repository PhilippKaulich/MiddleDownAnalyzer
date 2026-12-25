# -*- coding: utf-8 -*-
"""
Saves all results of an analysis (tables, plots and settings) in a new folder.
"""

import hashlib
import os
import platform
from collections import Counter

import matplotlib
import matplotlib.pyplot as plt
import pandas as pd

import MyPlots


PLOT_FORMATS = ("png", "pdf")


def sha256(file_name):
    h = hashlib.sha256()
    with open(file_name, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def create_result_folder(directory, name):
    """ Creates directory/name; existing folders are never overwritten """
    folder, i = os.path.join(directory, name), 2
    while True:
        try:
            os.mkdir(folder)
            return folder
        except FileExistsError:
            folder = os.path.join(directory, "{}_{}".format(name, i))
            i += 1


def _save_plot(folder, name, fig):
    try:
        for extension in PLOT_FORMATS:
            fig.savefig(os.path.join(folder, name + "." + extension), dpi=300,
                        bbox_inches="tight")
    finally:
        plt.close(fig)


def export_results(folder, cleavage_sites, specificity, missed_cleavages,
                   truncations, met_absolute, met_ratio, coverage, icelogo,
                   settings):
    """ settings: {name: value}, written to settings.txt """
    def save(df, name):
        df.to_csv(os.path.join(folder, name + ".csv"), index=False)

    cleavage_sites.to_csv(os.path.join(folder, "cleavage_sites.csv"))
    save(pd.DataFrame(list(specificity.items()),
                      columns=["Specificity", "#Peptides"]), "specificity")
    save(pd.DataFrame(sorted(Counter(missed_cleavages).items()),
                      columns=["#Missed Cleavages", "#Peptides"]), "missed_cleavages")
    # truncations = [N- and C-term, N-term, C-term truncated, Full length]
    save(pd.DataFrame({"Peptide Type": ["Internal", "C-term", "N-term", "Full length"],
                       "#Peptides": truncations}), "peptide_types")
    save(pd.DataFrame([[aa, *met_absolute[aa], met_ratio[aa]] for aa in met_absolute],
                      columns=["Amino Acid after Met", "Met cleaved",
                               "Met not-cleaved", "Ratio cleaved"]),
         "methionine_excision")
    save(coverage, "sequence_coverage")
    save(icelogo, "icelogo_windows")

    _save_plot(folder, "cleavage_sites",
               MyPlots.create_cleavage_site_plot(cleavage_sites, show=False))
    _save_plot(folder, "specificity",
               MyPlots.protease_specificity_pi_chart(specificity, show=False))
    _save_plot(folder, "missed_cleavages",
               MyPlots.create_histogram_missed_cleavages(missed_cleavages, show=False))
    _save_plot(folder, "peptide_types",
               MyPlots.truncations_pi_chart(truncations, show=False))
    if met_absolute:
        _save_plot(folder, "methionine_excision_ratio",
                   MyPlots.plot_methionin_cleaveage(met_ratio, show=False))
        _save_plot(folder, "methionine_excision_count",
                   MyPlots.plot_methionin_cleavaege_absolut(met_absolute, show=False))

    versions = {"Python": platform.python_version(), "pandas": pd.__version__,
                "matplotlib": matplotlib.__version__}
    with open(os.path.join(folder, "settings.txt"), "w", encoding="utf-8") as f:
        for key, value in {**settings, **versions}.items():
            f.write("{}: {}\n".format(key, value))
