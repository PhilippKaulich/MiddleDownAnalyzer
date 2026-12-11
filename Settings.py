# -*- coding: utf-8 -*-
"""
Created on Fri Jan  6 17:28:37 2023

@author: Phili
"""

class Settings:

    version = "2.1.0"

    about = """
        Middle-Down Analyzer
        v{}
        by Philipp T. Kaulich

        Manual: https://github.com/PhilippKaulich/MiddleDownAnalyzer
        Contact: p.kaulich@iem.uni-kiel.de
        """.format(version)


    aa_list = ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M',
                    'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y']
    not_cleaved = "not_cleaved"
    cleaved = "cleaved"
    proteoform_level = ""
    prsm_level = ""


    ### Enzymes ###
    # name: amino acids C-terminal of which the enzyme cleaves (X|X').
    # Used for specificity, missed cleavages and visualization.
    enzymes = {
        "GluC (D, E)": ["D", "E"],
        "GluC (E)": ["E"],
        }
    default_enzyme = "GluC (D, E)"


    ### IceLogo export ###
    # number of amino acids on each side of the cleavage site
    icelogo_flank = 5
    # fills positions beyond the protein termini
    icelogo_padding = "-"


    ### GUI ###
    gui_title = "Middle-Down Analyzer"
    fasta_file_filter = 'Fasta file (*.fasta *.fa *.faa);; All Files (*)'
    fasta_initialFilter = 'Fasta file (*.fasta *.fa *.faa)'
    proteoform_file_filter = 'txt file (*.txt);; csv file (*.csv);; tsv file (*.tsv);; All Files (*)'
    proteoform_initialFilter = 'txt file (*.txt)'

    database_prosight = "ProSight PD"
    database_toppic = "TopPIC"
    database_sequencelist = "Sequence list"

    database_sequence = "Sequence"
    database_prsms = "#PrSMs"


    export_file_filter = 'csv file (*.csv);; All Files (*)'
    export_initialFilter = 'csv file (*.csv)'
