# -*- coding: utf-8 -*-
"""
Created on Sun Sep  5 20:41:57 2021

@author: Phili

Graphical user interface of the Middle-Down Analyzer.

Layout: 1. Input (files, format, protease) -> Run analysis -> 2. Results
(summary, plots, protein view, export).
"""

import datetime
import functools
import os
import sys
import traceback
from collections import Counter

from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QComboBox, QCompleter, QFileDialog, QFrame, \
    QGridLayout, QHBoxLayout, QLabel, QLineEdit, QMessageBox, QProgressBar, \
    QPushButton, QSizePolicy, QVBoxLayout, QWidget

import AnalyzeCleavageSites
import ExportResults
import ReadProteoforms
from Settings import Settings
from ShowDataFrame import show_dataframe
from MyPlots import create_cleavage_site_plot, truncations_pi_chart, \
    plot_methionin_cleaveage, plot_methionin_cleavaege_absolut, \
    subsequence_visualization, protease_specificity_pi_chart, \
    create_histogram_missed_cleavages


# enable scaling high DPI mode
QtWidgets.QApplication.setAttribute(Qt.AA_EnableHighDpiScaling, True)
QtWidgets.QApplication.setAttribute(Qt.AA_UseHighDpiPixmaps, True)


ACCENT = "#2563eb"

STYLE = """
QMainWindow, QWidget#central { background: #f4f6f9; }
QWidget { font-family: "Segoe UI", Arial, sans-serif; font-size: 10pt; color: #1f2937; }
QLabel#title { font-size: 18pt; font-weight: 600; color: #111827; }
QLabel#subtitle { color: #6b7280; }
QFrame#card { background: white; border: 1px solid #e5e7eb; border-radius: 10px; }
QLabel#cardTitle { font-size: 12pt; font-weight: 600; color: #111827; }
QLabel#stepBadge { background: ACCENT; color: white; border-radius: 11px;
                   font-weight: 600; min-width: 22px; max-width: 22px;
                   min-height: 22px; max-height: 22px; qproperty-alignment: AlignCenter; }
QLabel#section { color: #6b7280; font-size: 8.5pt; font-weight: 600; }
QLabel#hint { color: #6b7280; }
QLabel#fieldLabel { color: #374151; }
QLineEdit, QComboBox { background: white; border: 1px solid #d1d5db; border-radius: 6px;
                       padding: 5px 8px; min-height: 20px; }
QLineEdit:focus, QComboBox:focus { border: 1px solid ACCENT; }
QLineEdit[readOnly="true"] { background: #f9fafb; color: #374151; }
QLineEdit:disabled, QComboBox:disabled { background: #f3f4f6; color: #9ca3af; }
QPushButton { background: white; border: 1px solid #d1d5db; border-radius: 6px;
              padding: 6px 14px; min-height: 22px; }
QPushButton:hover { background: #f3f4f6; border-color: #9ca3af; }
QPushButton:pressed { background: #e5e7eb; }
QPushButton:disabled { color: #9ca3af; background: #f9fafb; border-color: #e5e7eb; }
QPushButton#primary { background: ACCENT; color: white; border: none; font-weight: 600;
                      padding: 8px 22px; font-size: 11pt; }
QPushButton#primary:hover { background: #1d4ed8; }
QPushButton#primary:disabled { background: #93c5fd; color: #eff6ff; }
QPushButton#plot { text-align: left; padding: 8px 12px; min-height: 30px; }
QFrame#tile { background: #f9fafb; border: 1px solid #eef0f3; border-radius: 8px; }
QLabel#tileValue { font-size: 16pt; font-weight: 600; color: #111827; }
QLabel#tileLabel { color: #6b7280; font-size: 9pt; }
QProgressBar { border: none; background: #e5e7eb; border-radius: 3px; max-height: 6px; }
QProgressBar::chunk { background: ACCENT; border-radius: 3px; }
QStatusBar { background: white; border-top: 1px solid #e5e7eb; color: #4b5563; }
QMenuBar { background: white; border-bottom: 1px solid #e5e7eb; }
QMenuBar::item { padding: 4px 10px; background: transparent; }
QMenuBar::item:selected { background: #f3f4f6; }
QToolTip { background: #111827; color: white; border: none; padding: 4px; }
""".replace("ACCENT", ACCENT)


FASTA_EXTENSIONS = (".fasta", ".fa", ".faa")



def gui_action(func):
    """ Runs a button action; errors are shown in a message box instead of
    terminating the application (PyQt5 aborts on unhandled exceptions in
    slots). """
    @functools.wraps(func)
    def wrapper(self, *args):
        try:
            return func(self)
        except Exception as e:
            traceback.print_exc()
            while QtWidgets.QApplication.overrideCursor() is not None:
                QtWidgets.QApplication.restoreOverrideCursor()
            self.set_busy(False)
            self.statusBar().showMessage("Error: {}".format(e))
            QMessageBox.critical(self, "Error", str(e))
    return wrapper



def card(title, step=None):
    """ Returns (frame, content layout) of a white card with a title """
    frame = QFrame()
    frame.setObjectName("card")
    outer = QVBoxLayout(frame)
    outer.setContentsMargins(20, 16, 20, 18)
    outer.setSpacing(12)
    header = QHBoxLayout()
    header.setSpacing(10)
    if step is not None:
        badge = QLabel(str(step))
        badge.setObjectName("stepBadge")
        header.addWidget(badge)
    label = QLabel(title)
    label.setObjectName("cardTitle")
    header.addWidget(label)
    header.addStretch()
    outer.addLayout(header)
    return frame, outer, header



def section_label(text):
    label = QLabel(text.upper())
    label.setObjectName("section")
    return label



class Tile(QFrame):
    """ Summary number with a caption """
    def __init__(self, caption, tooltip=""):
        super().__init__()
        self.setObjectName("tile")
        self.setToolTip(tooltip)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 8, 12, 8)
        layout.setSpacing(0)
        self.value = QLabel("–")
        self.value.setObjectName("tileValue")
        caption_label = QLabel(caption)
        caption_label.setObjectName("tileLabel")
        layout.addWidget(self.value)
        layout.addWidget(caption_label)

    def set_value(self, value):
        self.value.setText(value)



class Ui(QtWidgets.QMainWindow):
    def __init__(self):
        super(Ui, self).__init__()
        self.setWindowTitle("{} v{}".format(Settings.gui_title, Settings.version))
        self.setAcceptDrops(True)
        self.settings = QtCore.QSettings("MiddleDownAnalyzer", "MiddleDownAnalyzer")

        self.fasta_file = None
        self.proteoform_file = None
        self.a = None                   # AnalyzeCleavageSites instance
        self.a_fasta_file = None        # fasta file loaded into self.a
        self.initialized = False

        self.build_ui()
        self.build_menu()
        self.update_state()
        self.statusBar().showMessage("Select a FASTA database and a search "
                                     "result file (or drop them on the window).")
        self.resize(900, 760)
        self.show()


    ### layout ###

    def build_ui(self):
        central = QWidget()
        central.setObjectName("central")
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(24, 18, 24, 18)
        root.setSpacing(16)

        # header
        title = QLabel(Settings.gui_title)
        title.setObjectName("title")
        subtitle = QLabel("Cleavage site, specificity and sequence coverage "
                          "analysis of middle-down peptides")
        subtitle.setObjectName("subtitle")
        header = QVBoxLayout()
        header.setSpacing(2)
        header.addWidget(title)
        header.addWidget(subtitle)
        root.addLayout(header)

        root.addWidget(self.build_input_card())
        root.addWidget(self.build_results_card())
        root.addStretch()


    def build_input_card(self):
        frame, layout, _ = card("Input", step=1)
        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(10)
        grid.setColumnStretch(1, 1)

        def field_label(text):
            label = QLabel(text)
            label.setObjectName("fieldLabel")
            return label

        # files
        self.edit_fasta = QLineEdit()
        self.edit_fasta.setReadOnly(True)
        self.edit_fasta.setPlaceholderText("Protein database used for the search (.fasta)")
        self.button_fasta = QPushButton("Browse…")
        self.button_fasta.clicked.connect(self.load_fasta_file)
        grid.addWidget(field_label("FASTA database"), 0, 0)
        grid.addWidget(self.edit_fasta, 0, 1, 1, 3)
        grid.addWidget(self.button_fasta, 0, 4)

        self.edit_results = QLineEdit()
        self.edit_results.setReadOnly(True)
        self.edit_results.setPlaceholderText("Identified peptides (ProSight PD / TopPIC export or sequence list)")
        self.button_results = QPushButton("Browse…")
        self.button_results.clicked.connect(self.load_proteoform_file)
        grid.addWidget(field_label("Search results"), 1, 0)
        grid.addWidget(self.edit_results, 1, 1, 1, 3)
        grid.addWidget(self.button_results, 1, 4)

        # options
        self.combo_format = QComboBox()
        self.combo_format.addItems([Settings.database_prosight,
                                    Settings.database_toppic,
                                    Settings.database_sequencelist])
        self.combo_format.setToolTip(
            "ProSight PD: proteoform export (txt) from Proteome Discoverer\n"
            "TopPIC: proteoform table (csv/tsv)\n"
            "Sequence list: csv/tsv with a 'Sequence' column (optional '#PrSMs')")
        self.combo_version = QComboBox()
        self.combo_version.addItems(["ProSight v4.2", "ProSight v4.1", "ProSight v4.0"])
        self.combo_version.setToolTip("ProSight PD version used for the search")
        self.combo_enzyme = QComboBox()
        self.combo_enzyme.addItems(list(Settings.enzymes.keys()))
        self.combo_enzyme.setCurrentText(Settings.default_enzyme)
        self.combo_enzyme.setToolTip(
            "Protease used for the digestion.\n"
            "GluC (D, E): cleavage after Asp and Glu (e.g. phosphate buffer)\n"
            "GluC (E): cleavage after Glu (e.g. ammonium bicarbonate buffer)")

        options = QHBoxLayout()
        options.setSpacing(10)
        options.addWidget(self.combo_format, 2)
        options.addWidget(self.combo_version, 2)
        options.addSpacing(16)
        options.addWidget(field_label("Protease"))
        options.addWidget(self.combo_enzyme, 2)
        grid.addWidget(field_label("Result format"), 2, 0)
        grid.addLayout(options, 2, 1, 1, 4)
        layout.addLayout(grid)

        self.combo_format.currentTextChanged.connect(lambda _: self.invalidate_results())
        self.combo_version.currentTextChanged.connect(lambda _: self.invalidate_results())
        self.combo_enzyme.currentTextChanged.connect(lambda _: self.invalidate_results())

        # run
        run_row = QHBoxLayout()
        self.progress_bar = QProgressBar()
        self.progress_bar.setTextVisible(False)
        self.progress_bar.setRange(0, 100)
        self.progress_bar.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.progress_bar.setVisible(False)
        self.label_run_hint = QLabel()
        self.label_run_hint.setObjectName("hint")
        self.button_run = QPushButton("Run analysis")
        self.button_run.setObjectName("primary")
        self.button_run.setCursor(Qt.PointingHandCursor)
        self.button_run.clicked.connect(self.initialization)
        run_row.addWidget(self.label_run_hint, 1)
        run_row.addWidget(self.progress_bar, 1)
        run_row.addSpacing(12)
        run_row.addWidget(self.button_run)
        layout.addLayout(run_row)
        return frame


    def build_results_card(self):
        frame, layout, header = card("Results", step=2)
        self.label_results_info = QLabel()
        self.label_results_info.setObjectName("hint")
        header.addWidget(self.label_results_info)
        self.results_widgets = []

        # summary tiles
        tiles = QHBoxLayout()
        tiles.setSpacing(10)
        self.tile_peptides = Tile("Peptides", "Number of sequences in the result file")
        self.tile_proteins = Tile("Proteins", "Proteins with at least one assigned peptide")
        self.tile_sites = Tile("Cleavage sites", "N- and C-terminal cleavage sites (X|X') "
                               "that could be assigned unambiguously")
        self.tile_specific = Tile("Full-specific", "Peptides with protease-specific "
                                  "N- and C-terminus")
        self.tile_coverage = Tile("Median coverage", "Median sequence coverage of the "
                                  "identified proteins")
        for tile in [self.tile_peptides, self.tile_proteins, self.tile_sites,
                     self.tile_specific, self.tile_coverage]:
            tiles.addWidget(tile)
        layout.addLayout(tiles)

        # plots
        layout.addWidget(section_label("Plots"))
        plots = QGridLayout()
        plots.setSpacing(8)
        plot_buttons = [
            ("Cleavage sites", "Heatmap of the amino acids at the cleavage sites "
             "(X|X')", self.plot_potential_cleavage_site),
            ("Specificity", "Full-, semi- and un-specific peptides",
             self.plot_specificity),
            ("Missed cleavages", "Histogram of missed cleavages per peptide",
             self.plot_missed_cleavages),
            ("Peptide types", "N-terminal, C-terminal, internal and full-length "
             "peptides", self.plot_truncations),
            ("Methionine excision", "N-terminal methionine excision depending on "
             "the second amino acid", self.plot_methionine_cleavage),
            ("Sequence coverage table", "Sequence coverage and number of peptides "
             "for each protein", self.show_sequence_coverage),
            ]
        for i, (text, tooltip, slot) in enumerate(plot_buttons):
            button = QPushButton(text)
            button.setObjectName("plot")
            button.setToolTip(tooltip)
            button.setCursor(Qt.PointingHandCursor)
            button.clicked.connect(slot)
            plots.addWidget(button, i // 3, i % 3)
            self.results_widgets.append(button)
        layout.addLayout(plots)

        # protein view and export side by side
        bottom = QHBoxLayout()
        bottom.setSpacing(24)

        protein = QVBoxLayout()
        protein.setSpacing(8)
        protein.addWidget(section_label("Protein view"))
        protein_row = QHBoxLayout()
        self.edit_accession = QLineEdit()
        self.edit_accession.setPlaceholderText("e.g. P04406")
        self.edit_accession.returnPressed.connect(lambda: self.analyze_accession())
        self.button_accession = QPushButton("Show peptides")
        self.button_accession.setToolTip("Plot all identified peptides of this "
                                         "protein along its sequence")
        self.button_accession.clicked.connect(self.analyze_accession)
        protein_row.addWidget(self.edit_accession, 1)
        protein_row.addWidget(self.button_accession)
        protein.addLayout(protein_row)
        self.results_widgets += [self.edit_accession, self.button_accession]

        export = QVBoxLayout()
        export.setSpacing(8)
        export.addWidget(section_label("Export"))
        export_row = QHBoxLayout()
        self.button_export_all = QPushButton("All results…")
        self.button_export_all.setToolTip("Save all tables (CSV), plots (PNG, PDF) "
                                          "and the settings in a new folder")
        self.button_export_all.clicked.connect(self.export_all)
        self.button_export = QPushButton("Cleavage sites")
        self.button_export.setToolTip("X|X' counts of the heatmap (CSV)")
        self.button_export.clicked.connect(self.export_data)
        self.button_icelogo = QPushButton("IceLogo windows")
        self.button_icelogo.setToolTip("Sequence windows P5–P5' around all "
                                       "cleavage sites (CSV, for IceLogo / "
                                       "createIcelogo.py)")
        self.button_icelogo.clicked.connect(self.export_icelogo_data)
        export_row.addWidget(self.button_export_all)
        export_row.addWidget(self.button_export)
        export_row.addWidget(self.button_icelogo)
        export.addLayout(export_row)
        self.results_widgets += [self.button_export_all, self.button_export,
                                 self.button_icelogo]

        bottom.addLayout(protein, 1)
        bottom.addLayout(export, 1)
        layout.addLayout(bottom)
        return frame


    def build_menu(self):
        menu_file = self.menuBar().addMenu("&File")
        action = menu_file.addAction("Open FASTA database…")
        action.triggered.connect(lambda _=False: self.load_fasta_file())
        action = menu_file.addAction("Open search results…")
        action.triggered.connect(lambda _=False: self.load_proteoform_file())
        menu_file.addSeparator()
        action = menu_file.addAction("Exit")
        action.triggered.connect(lambda _=False: self.close())

        menu_tools = self.menuBar().addMenu("&Tools")
        self.action_database = menu_tools.addAction(
            "Theoretical cleavage sites of the FASTA database")
        self.action_database.triggered.connect(lambda _=False: self.database_analysis())

        menu_help = self.menuBar().addMenu("&Help")
        action = menu_help.addAction("Manual (GitHub)")
        action.triggered.connect(lambda _=False: QtGui.QDesktopServices.openUrl(
            QtCore.QUrl("https://github.com/PhilippKaulich/MiddleDownAnalyzer")))
        action = menu_help.addAction("About")
        action.triggered.connect(lambda _=False: self.show_about())


    ### state ###

    def update_state(self):
        """ Enables widgets depending on the loaded data """
        files_loaded = bool(self.fasta_file) and bool(self.proteoform_file)
        self.button_run.setEnabled(files_loaded)
        self.action_database.setEnabled(bool(self.fasta_file))
        self.combo_version.setVisible(
            self.combo_format.currentText() == Settings.database_prosight)
        for widget in self.results_widgets:
            widget.setEnabled(self.initialized)
        if not files_loaded:
            missing = [name for name, f in [("FASTA database", self.fasta_file),
                       ("search results", self.proteoform_file)] if not f]
            self.label_run_hint.setText("Select the " + " and the ".join(missing) + ".")
        elif not self.initialized:
            self.label_run_hint.setText("Ready.")
        if not self.initialized:
            self.label_results_info.setText("Run the analysis to see results.")
            for tile in [self.tile_peptides, self.tile_proteins, self.tile_sites,
                         self.tile_specific, self.tile_coverage]:
                tile.set_value("–")


    def invalidate_results(self):
        if self.initialized:
            self.initialized = False
            self.statusBar().showMessage("Input changed – run the analysis again "
                                         "to update the results.")
        self.update_state()


    def set_busy(self, busy):
        self.progress_bar.setVisible(busy)
        self.label_run_hint.setVisible(not busy)
        self.button_run.setText("Analyzing…" if busy else "Run analysis")
        for widget in [self.button_run, self.button_fasta, self.button_results,
                       self.combo_format, self.combo_version, self.combo_enzyme]:
            widget.setEnabled(not busy)
        if not busy:
            self.update_state()
        QtWidgets.QApplication.processEvents()


    def cleavage_residues(self):
        return Settings.enzymes[self.combo_enzyme.currentText()]


    def get_analyzer(self):
        """ Returns AnalyzeCleavageSites for the selected fasta file; the
        fasta file is only read again if it changed """
        if self.a is None or self.a_fasta_file != self.fasta_file:
            self.statusBar().showMessage("Reading FASTA database…")
            QtWidgets.QApplication.processEvents()
            self.a = AnalyzeCleavageSites.AnalyzeCleavageSites(
                self.fasta_file, self.cleavage_residues())
            self.a_fasta_file = self.fasta_file
        self.a.cleavage_residues = list(self.cleavage_residues())
        return self.a


    def last_directory(self):
        return self.settings.value("last_directory", "")


    def remember_directory(self, file_name):
        self.settings.setValue("last_directory", os.path.dirname(file_name))


    def get_save_file_name(self, caption, default_name):
        file_name = QFileDialog.getSaveFileName(self, caption,
                os.path.join(self.last_directory(), default_name),
                Settings.export_file_filter, Settings.export_initialFilter)[0]
        if file_name:
            self.remember_directory(file_name)
        return file_name


    def progress(self, i, total):
        self.progress_bar.setValue(int(100 * i / total) if total else 100)
        self.statusBar().showMessage("Analyzing… {} of {} sequences".format(i, total))
        QtWidgets.QApplication.processEvents()


    ### file selection ###

    def set_fasta_file(self, file_name):
        self.fasta_file = file_name
        self.edit_fasta.setText(os.path.basename(file_name))
        self.edit_fasta.setToolTip(file_name)
        self.remember_directory(file_name)
        self.invalidate_results()


    def set_proteoform_file(self, file_name):
        self.proteoform_file = file_name
        self.edit_results.setText(os.path.basename(file_name))
        self.edit_results.setToolTip(file_name)
        self.remember_directory(file_name)
        # guess the format from the file
        extension = os.path.splitext(file_name)[1].lower()
        if extension in (".csv", ".tsv") and \
                self.combo_format.currentText() == Settings.database_prosight:
            self.combo_format.setCurrentText(Settings.database_sequencelist)
        self.invalidate_results()


    @gui_action
    def load_fasta_file(self):
        file_name = QFileDialog.getOpenFileName(self, 'Select FASTA database',
            self.last_directory(), Settings.fasta_file_filter,
            Settings.fasta_initialFilter)[0]
        if file_name:   # empty if the dialog was cancelled
            self.set_fasta_file(file_name)


    @gui_action
    def load_proteoform_file(self):
        file_name = QFileDialog.getOpenFileName(self, 'Select search results',
            self.last_directory(), Settings.proteoform_file_filter,
            Settings.proteoform_initialFilter)[0]
        if file_name:
            self.set_proteoform_file(file_name)


    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            event.acceptProposedAction()


    def dropEvent(self, event):
        for url in event.mimeData().urls():
            file_name = url.toLocalFile()
            if not os.path.isfile(file_name):
                continue
            if file_name.lower().endswith(FASTA_EXTENSIONS):
                self.set_fasta_file(file_name)
            else:
                self.set_proteoform_file(file_name)


    ### analysis ###

    @gui_action
    def initialization(self):
        if not self.fasta_file or not self.proteoform_file:
            raise ValueError("Please select a FASTA database and a search "
                             "result file first.")
        self.initialized = False
        self.update_state()
        self.set_busy(True)
        QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            a = self.get_analyzer()
            r = ReadProteoforms.ReadProteoforms()
            database_search = self.combo_format.currentText()
            if database_search == Settings.database_prosight:
                pd_version = self.combo_version.currentText()
                df = r.read_prosight_results(self.proteoform_file, pd_version=pd_version)
                df = df.dropna(subset=[r.sequence])
                proteoforms = list(df[r.sequence])
                prsms = list(df[r.prsms])
            elif database_search == Settings.database_toppic:
                df = r.read_toppic_results(self.proteoform_file)
                proteoforms = list(dict.fromkeys(df["cleanSeq"].dropna()))
                prsms = [1] * len(proteoforms)
            elif database_search == Settings.database_sequencelist:
                df = r.read_sequence_list(self.proteoform_file)
                proteoforms = list(df[Settings.database_sequence])
                prsms = list(df[Settings.database_prsms])
            else:
                raise ValueError("Unknown file format: {}".format(database_search))
            if not proteoforms:
                raise ValueError("No sequences found in {}".format(
                    os.path.basename(self.proteoform_file)))

            self.potential_cleavage, self.accession_proteoforms, self.truncations, \
            self.met_cleav, self.protease_specificity, self.data_icelogo_df = \
                    a.find_subsequence_termini(proteoforms, prsms, self.progress)
            self.missed_cleavages = a.analyze_missed_cleavages(proteoforms)
            self.run_settings = self.collect_settings(len(proteoforms))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
            self.set_busy(False)
        if not self.accession_proteoforms:
            raise ValueError("None of the sequences was found in the FASTA "
                             "database. Was the correct database selected?")

        # accession completer
        all_accessions = sorted(self.accession_proteoforms.keys())
        completer_acc = QCompleter(all_accessions, self)
        completer_acc.setCaseSensitivity(Qt.CaseInsensitive)
        completer_acc.setFilterMode(Qt.MatchContains)
        self.edit_accession.setCompleter(completer_acc)

        self.initialized = True
        self.update_state()
        self.show_summary(proteoforms)


    def show_summary(self, proteoforms):
        found = set(peptide[2] for _, peptides 
                    in self.accession_proteoforms.values() for peptide in peptides)
        n_assigned = sum(sequence in found for sequence in proteoforms)
        n_specificity = sum(self.protease_specificity.values())
        full_specific = self.protease_specificity["Full-specific"] / n_specificity \
            if n_specificity else 0
        coverage = sorted(len(set(i for s, e, _, _ in peptides for i in range(s, e)))
                          / len(sequence) for sequence, peptides
                          in self.accession_proteoforms.values())
        median_coverage = coverage[len(coverage) // 2] if coverage else 0

        self.tile_peptides.set_value("{:,}".format(len(proteoforms)))
        self.tile_proteins.set_value("{:,}".format(len(self.accession_proteoforms)))
        self.tile_sites.set_value("{:,}".format(int(self.potential_cleavage.sum().sum())))
        self.tile_specific.set_value("{:.0%}".format(full_specific))
        self.tile_coverage.set_value("{:.0%}".format(median_coverage))

        not_found = len(proteoforms) - n_assigned
        info = "{} · {}".format(os.path.basename(self.proteoform_file),
                                self.combo_enzyme.currentText())
        self.label_results_info.setText(info)
        self.label_run_hint.setText("Done." + (" {} sequences not found in the "
                                    "database.".format(not_found) if not_found > 0 else ""))
        self.statusBar().showMessage("Analysis finished: {} of {} sequences "
                                     "assigned to {} proteins.".format(
                                         n_assigned, len(proteoforms),
                                         len(self.accession_proteoforms)))


    @gui_action
    def plot_missed_cleavages(self):
        if not self.missed_cleavages:
            raise ValueError("No sequences to analyze.")
        create_histogram_missed_cleavages(self.missed_cleavages)


    @gui_action
    def plot_potential_cleavage_site(self):
        create_cleavage_site_plot(self.potential_cleavage)


    @gui_action
    def plot_truncations(self):
        print("Truncations", self.truncations)
        truncations_pi_chart(self.truncations)


    @gui_action
    def plot_specificity(self):
        print("Protease Specificity", self.protease_specificity)
        protease_specificity_pi_chart(self.protease_specificity)


    @gui_action
    def show_sequence_coverage(self):
        df = self.a.coverage_dataframe(self.accession_proteoforms)
        show_dataframe(df, "Sequence Coverage", os.path.join(self.last_directory(),
                       self._export_base_name() + "_sequence_coverage.csv"),
                       coverage_column="Visualization", parent=self)


    def analyze_met_cleavage(self, d):
        absolut_cleaved_sum = {}
        notcleaved = Counter(d[Settings.not_cleaved])
        print("Number of not-cleaved Start-Methionins", len(d[Settings.not_cleaved]))
        cleaved = Counter(d[Settings.cleaved])
        print("Number of cleaved Start-Methionins", len(d[Settings.cleaved]))
        ration_cleaved_sum = {}
        print("AA\tCleaved\tNot-Cleaved")
        for aa in Settings.aa_list:
            if aa not in notcleaved and aa not in cleaved: continue
            absolut_cleaved_sum[aa] = [cleaved[aa], notcleaved[aa]]
            print(aa, cleaved[aa], "\t", notcleaved[aa])
            ration_cleaved_sum[aa] = cleaved[aa] / (cleaved[aa] + notcleaved[aa])
        return absolut_cleaved_sum, ration_cleaved_sum


    @gui_action
    def plot_methionine_cleavage(self):
        met_cleav_absolut, met_cleav_ratio = self.analyze_met_cleavage(self.met_cleav)
        if not met_cleav_absolut:
            raise ValueError("No N-terminal peptides (with or without start "
                             "methionine) were identified.")
        plot_methionin_cleaveage(met_cleav_ratio)
        plot_methionin_cleavaege_absolut(met_cleav_absolut)


    @gui_action
    def database_analysis(self):
        if not self.fasta_file:
            raise ValueError("Please select a FASTA database first.")
        QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            a = self.get_analyzer()
            self.statusBar().showMessage("Counting all X|X' pairs in the database…")
            QtWidgets.QApplication.processEvents()
            df = a.analyze_aa_content_in_database(plot=False)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.statusBar().showMessage("FASTA database: {:,} proteins".format(
            len(a.fasta_dict)))
        create_cleavage_site_plot(df, name="Theoretical Cleavage Sites")


    @gui_action
    def analyze_accession(self):
        if not self.initialized:
            return
        text = self.edit_accession.text().strip()
        if not text:
            raise ValueError("Please enter a protein accession.")
        lookup = {acc.upper(): acc for acc in self.accession_proteoforms}
        accession = lookup.get(text.upper())
        if accession is None:
            raise ValueError("No identified peptides for accession '{}'."
                             .format(text))
        protein_sequence, ll = self.accession_proteoforms[accession]
        subsequence_visualization(ll, protein_sequence, accession,
                                  self.cleavage_residues())


    ### export ###

    def _export_base_name(self):
        return os.path.splitext(os.path.basename(self.proteoform_file))[0]


    def collect_settings(self, number_of_sequences):
        """ Input files and options of the current run (for the export) """
        result_format = self.combo_format.currentText()
        if result_format == Settings.database_prosight:
            result_format += " ({})".format(self.combo_version.currentText())
        return {
            "Program": "{} v{}".format(Settings.gui_title, Settings.version),
            "Analysis date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "FASTA database": os.path.basename(self.fasta_file),
            "FASTA database SHA-256": ExportResults.sha256(self.fasta_file),
            "Search results": os.path.basename(self.proteoform_file),
            "Search results SHA-256": ExportResults.sha256(self.proteoform_file),
            "Result format": result_format,
            "Protease": self.combo_enzyme.currentText(),
            "Cleavage C-terminal to": ", ".join(self.cleavage_residues()),
            "Number of sequences": number_of_sequences,
            "Number of proteins": len(self.accession_proteoforms),
            }


    @gui_action
    def export_all(self):
        directory = QFileDialog.getExistingDirectory(self,
            "Select a folder (a new subfolder is created)", self.last_directory())
        if not directory:
            return
        self.settings.setValue("last_directory", directory)
        self.statusBar().showMessage("Exporting all results…")
        QtWidgets.QApplication.setOverrideCursor(Qt.WaitCursor)
        QtWidgets.QApplication.processEvents()
        try:
            met_absolute, met_ratio = self.analyze_met_cleavage(self.met_cleav)
            folder = ExportResults.create_result_folder(directory,
                        self._export_base_name() + "_results")
            ExportResults.export_results(folder, self.potential_cleavage,
                self.protease_specificity, self.missed_cleavages, self.truncations,
                met_absolute, met_ratio,
                self.a.coverage_dataframe(self.accession_proteoforms),
                self.data_icelogo_df, self.run_settings)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.statusBar().showMessage("Saved all results in {}".format(
            os.path.normpath(folder)))


    @gui_action
    def export_icelogo_data(self):
        file_name = self.get_save_file_name('Save IceLogo windows as',
                    self._export_base_name() + "_icelogo.csv")
        if not file_name:
            return
        self.data_icelogo_df.to_csv(file_name, index=False)
        self.statusBar().showMessage("Saved {}".format(file_name))


    @gui_action
    def export_data(self):
        file_name = self.get_save_file_name('Save cleavage sites as',
                    self._export_base_name() + "_cleavage_sites.csv")
        if not file_name:
            return
        self.potential_cleavage.to_csv(file_name)
        self.statusBar().showMessage("Saved {}".format(file_name))


    def show_about(self):
        QMessageBox.about(self, "About",
            "<h3>{}</h3><p>Version {}</p><p>by Philipp T. Kaulich</p>"
            "<p><a href='https://github.com/PhilippKaulich/MiddleDownAnalyzer'>"
            "github.com/PhilippKaulich/MiddleDownAnalyzer</a></p>"
            "<p>Contact: p.kaulich@iem.uni-kiel.de</p>".format(
                Settings.gui_title, Settings.version))



def main():
    app = QtWidgets.QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setStyleSheet(STYLE)
    window = Ui()  # keep a reference while the application runs
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
