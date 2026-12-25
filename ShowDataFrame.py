# -*- coding: utf-8 -*-
"""
Table window for dataframes: sort by clicking on a column header, filter,
copy (Ctrl+C) and save as csv file.
"""

import numbers

from PyQt5 import QtCore, QtGui, QtWidgets
from PyQt5.QtCore import Qt


SORT_ROLE = Qt.UserRole


class DataFrameModel(QtCore.QAbstractTableModel):
    def __init__(self, df, parent=None):
        super().__init__(parent)
        self.columns = [str(c) for c in df.columns]
        # plain python values: numbers are sorted as numbers
        self.rows = [list(row) for row in df.astype(object).itertuples(index=False)]

    def rowCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QtCore.QModelIndex()):
        return 0 if parent.isValid() else len(self.columns)

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid():
            return None
        value = self.rows[index.row()][index.column()]
        is_number = isinstance(value, numbers.Number)
        if role == Qt.DisplayRole:
            return str(value)
        if role == SORT_ROLE:
            return float(value) if is_number else str(value)
        if role == Qt.TextAlignmentRole and is_number:
            return int(Qt.AlignRight | Qt.AlignVCenter)
        return None

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if role != Qt.DisplayRole:
            return None
        return self.columns[section] if orientation == Qt.Horizontal else section + 1


class CoverageDelegate(QtWidgets.QStyledItemDelegate):
    """ Draws the sequence coverage string ('.' = covered) as a bar """
    def paint(self, painter, option, index):
        painter.save()
        if option.state & QtWidgets.QStyle.State_Selected:
            painter.fillRect(option.rect, option.palette.highlight())
        rect = QtCore.QRectF(option.rect).adjusted(6, 7, -6, -7)
        painter.fillRect(rect, QtGui.QColor("#e5e7eb"))
        text = index.data() or ""
        width = rect.width() / max(len(text), 1)
        start = None
        for i, character in enumerate(text + " "):
            if character == "." and start is None:
                start = i
            elif character != "." and start is not None:
                painter.fillRect(QtCore.QRectF(rect.left() + start * width, rect.top(),
                                 (i - start) * width, rect.height()),
                                 QtGui.QColor("#2563eb"))
                start = None
        painter.restore()


class DataFrameWindow(QtWidgets.QWidget):
    def __init__(self, df, title, file_name="table.csv", coverage_column=None,
                 parent=None):
        super().__init__(parent, Qt.Window)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setWindowTitle(title)
        self.df = df
        self.file_name = file_name

        self.model = DataFrameModel(df, self)
        self.proxy = QtCore.QSortFilterProxyModel(self)
        self.proxy.setSourceModel(self.model)
        self.proxy.setSortRole(SORT_ROLE)
        self.proxy.setFilterCaseSensitivity(Qt.CaseInsensitive)
        self.proxy.setFilterKeyColumn(0)

        self.view = QtWidgets.QTableView()
        self.view.setModel(self.proxy)
        self.view.setSortingEnabled(True)
        self.view.sortByColumn(-1, Qt.AscendingOrder)   # keep order of df
        self.view.setAlternatingRowColors(True)
        self.view.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.view.resizeColumnsToContents()
        if coverage_column in self.model.columns:
            column = self.model.columns.index(coverage_column)
            self.view.setItemDelegateForColumn(column, CoverageDelegate(self.view))
            self.view.setColumnWidth(column, 320)
        self.view.horizontalHeader().setStretchLastSection(True)

        self.edit_filter = QtWidgets.QLineEdit()
        self.edit_filter.setPlaceholderText("Filter: " + self.model.columns[0])
        self.edit_filter.setClearButtonEnabled(True)
        self.edit_filter.textChanged.connect(self.filter_changed)
        self.label_count = QtWidgets.QLabel()
        self.button_save = QtWidgets.QPushButton("Save as CSV…")
        self.button_save.setToolTip("Saves the complete table (without filter)")
        self.button_save.clicked.connect(self.save)
        copy = QtWidgets.QShortcut(QtGui.QKeySequence.Copy, self.view)
        copy.setContext(Qt.WidgetShortcut)
        copy.activated.connect(self.copy_selection)

        top = QtWidgets.QHBoxLayout()
        top.addWidget(self.edit_filter, 1)
        top.addWidget(self.label_count)
        top.addWidget(self.button_save)
        layout = QtWidgets.QVBoxLayout(self)
        layout.addLayout(top)
        layout.addWidget(self.view)
        self.filter_changed("")
        # wide enough for all columns, but not wider than the screen
        screen = QtWidgets.QApplication.primaryScreen().availableGeometry()
        self.resize(min(self.view.horizontalHeader().length() + 100,
                        int(screen.width() * 0.95)), min(600, screen.height()))

    def filter_changed(self, text):
        self.proxy.setFilterFixedString(text.strip())
        self.label_count.setText("{:,} of {:,} rows".format(
            self.proxy.rowCount(), self.model.rowCount()))

    def copy_selection(self):
        indexes = sorted(self.view.selectedIndexes(),
                         key=lambda i: (i.row(), i.column()))
        rows = {}
        for index in indexes:
            rows.setdefault(index.row(), []).append(str(index.data()))
        QtWidgets.QApplication.clipboard().setText(
            "\n".join("\t".join(row) for row in rows.values()))

    def save(self):
        file_name = QtWidgets.QFileDialog.getSaveFileName(self, "Save table as",
            self.file_name, "csv file (*.csv);; All Files (*)")[0]
        if not file_name:
            return
        try:
            self.df.to_csv(file_name, index=False)
        except OSError as e:    # e.g. file is open in Excel
            QtWidgets.QMessageBox.critical(self, "Error", str(e))


def show_dataframe(df, title="Table", file_name="table.csv",
                   coverage_column=None, parent=None):
    window = DataFrameWindow(df, title, file_name, coverage_column, parent)
    window.show()
    return window
