# -*- coding: utf-8 -*-
"""Dialog that shows the dependency status and installs them with pip."""

from qgis.PyQt.QtCore import QProcess, QProcessEnvironment
from qgis.PyQt.QtGui import QFontDatabase
from qgis.PyQt.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QVBoxLayout,
)

from . import deps


class DependencyDialog(QDialog):

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("TopoToolbox - Python dependencies")
        self.resize(760, 520)
        self.process = None
        self.python = None

        layout = QVBoxLayout(self)
        self.label = QLabel()
        self.label.setWordWrap(True)
        layout.addWidget(self.label)
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setFont(QFontDatabase.systemFont(
            QFontDatabase.SystemFont.FixedFont))
        layout.addWidget(self.text)

        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        self.install_button = self.buttons.addButton(
            "Install / update dependencies",
            QDialogButtonBox.ButtonRole.ActionRole)
        self.refresh_button = self.buttons.addButton(
            "Refresh", QDialogButtonBox.ButtonRole.ActionRole)
        self.buttons.rejected.connect(self.reject)
        self.install_button.clicked.connect(self.install)
        self.refresh_button.clicked.connect(lambda: self.refresh())
        layout.addWidget(self.buttons)
        self.refresh()

    def refresh(self, keep_log=False):
        ok = deps.is_available()
        if ok:
            self.label.setText(
                "<b>topotoolbox is installed and working.</b> All algorithms "
                "are available in the Processing Toolbox under "
                "'TopoToolbox'.")
        else:
            self.label.setText(
                "<b>topotoolbox is not available.</b> Click 'Install / update "
                "dependencies' to install it with pip into the Python used by"
                " QGIS (internet connection needed), then restart QGIS."
                "<br>Error: {}".format(deps.last_error() or "-"))
        if keep_log:
            self.append("\n" + deps.status_report())
        else:
            self.text.setPlainText(deps.status_report())

    def append(self, text):
        self.text.appendPlainText(text.rstrip("\n"))

    def install(self):
        if self.process is not None:
            return
        self.python = deps.python_interpreter()
        if not self.python:
            QMessageBox.warning(
                self, "TopoToolbox",
                "Could not find the Python executable used by QGIS.\n\n" +
                deps.manual_install_hint())
            return
        npv = deps.numpy_version()
        if npv and deps._version_tuple(npv) < deps.MIN_NUMPY:
            answer = QMessageBox.question(
                self, "TopoToolbox",
                "QGIS uses numpy {}. topotoolbox needs numpy 2, so pip will "
                "install numpy 2 for your user. Other plugins or GDAL tools "
                "compiled against numpy 1 may stop working.\n\nContinue?"
                .format(npv),
                QMessageBox.StandardButton.Yes |
                QMessageBox.StandardButton.No)
            if answer != QMessageBox.StandardButton.Yes:
                return
        cmd = deps.pip_command(self.python, include_optional=True,
                               upgrade=deps.is_available())
        self.append("\n$ " + " ".join(cmd) + "\n")
        self.process = QProcess(self)
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONIOENCODING", "utf-8")
        env.insert("PIP_DISABLE_PIP_VERSION_CHECK", "1")
        self.process.setProcessEnvironment(env)
        self.process.setProcessChannelMode(
            QProcess.ProcessChannelMode.MergedChannels)
        self.process.readyReadStandardOutput.connect(self._read_output)
        self.process.finished.connect(self._finished)
        self.process.errorOccurred.connect(self._error)
        self.install_button.setEnabled(False)
        self.refresh_button.setEnabled(False)
        self.process.start(cmd[0], cmd[1:])

    def _read_output(self):
        if self.process is None:
            return
        data = bytes(self.process.readAllStandardOutput().data())
        self.append(data.decode("utf-8", errors="replace"))

    def _error(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self.append("Could not start {}".format(self.python))
            self._done(False)

    def _finished(self, code, status=None):
        ok = (code == 0)
        self._done(ok)

    def _done(self, ok):
        self.process = None
        self.install_button.setEnabled(True)
        self.refresh_button.setEnabled(True)
        if ok:
            available = deps.is_available()
            self.append("\nInstallation finished.")
            self.refresh(keep_log=True)
            QMessageBox.information(
                self, "TopoToolbox",
                "The dependencies were installed." +
                ("" if available else
                 "\nPlease restart QGIS to load them.") +
                "\nRestarting QGIS is recommended in any case.")
        else:
            self.append("\nThe installation failed. See the messages above."
                        "\n\n" + deps.manual_install_hint())

    def reject(self):
        if self.process is not None:
            self.process.kill()
            self.process.waitForFinished(3000)
            self.process = None
        super().reject()
