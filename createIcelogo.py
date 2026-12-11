# -*- coding: utf-8 -*-
"""
Created on Thu Mar 23 11:27:42 2023

@author: Philipp

Creates a sequence logo from the "Export Data for IceLogo" file.

Usage: python createIcelogo.py <exported.csv> [N-term|C-term]
"""

import sys

import logomaker as lm
import matplotlib.pyplot as plt
import pandas as pd


def create_logo(file_name, column="N-term"):
    data = pd.read_csv(file_name)
    sequences = data[column].dropna().tolist()
    # count matrix; "-" marks positions beyond the protein termini
    counts = lm.alignment_to_matrix(sequences, to_type="probability",
                                    characters_to_ignore="-")
    logo = lm.Logo(df=counts,
                   fade_below=0.5,
                   shade_below=0.5,
                   stack_order='small_on_top',
                   figsize=(10,3))
    flank = len(sequences[0]) // 2
    logo.ax.set_xticks(range(len(counts.index)))
    logo.ax.set_xticklabels(["P{}".format(flank - i) for i in range(flank)] +
                            ["P{}'".format(i + 1) for i in range(flank)])
    logo.ax.set_xlabel('Position', fontsize=14)
    logo.ax.set_ylabel("Probability", fontsize=14)
    logo.ax.set_title("{} cleavage sites (n = {})".format(column, len(sequences)))
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    create_logo(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "N-term")
