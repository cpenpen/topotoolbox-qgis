# -*- coding: utf-8 -*-
"""Dialog that shows the dependency status and installs them with pip."""

import sys

from qgis.PyQt.QtCore import (
    QProcess,
    QProcessEnvironment,
    QThread,
    pyqtSignal,
)
from qgis.PyQt.QtGui import QFontDatabase, QTextCursor
from qgis.PyQt.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QVBoxLayout,
)

from . import deps


class _InProcessPip(QThread):
    """Runs pip inside QGIS (when there is no separate python executable)."""

    output = pyqtSignal(str)
    done = pyqtSignal(int)

    def __init__(self, args, parent=None):
        super().__init__(parent)
        self.args = args

    def run(self):
        code = deps.run_pip_in_process(self.args, self.output.emit)
        self.done.emit(int(code))


class DependencyDialog(QDialog):

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("TopoToolbox - Python dependencies")
        self.resize(760, 520)
        self.process = None
        self.thread = None
        self.python = None
        self.steps = []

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

    def busy(self):
        return self.process is not None or self.thread is not None

    def install(self):
        if self.busy():
            return
        problem = deps.python_problem()
        if problem and sys.version_info[:2] < deps.MIN_PYTHON:
            QMessageBox.warning(self, "TopoToolbox", problem)
            self.append("\n" + problem)
            return
        if problem:
            answer = QMessageBox.question(
                self, "TopoToolbox", problem + "\n\nTry anyway?",
                QMessageBox.StandardButton.Yes |
                QMessageBox.StandardButton.No)
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.append("\nLooking for the Python executable used by QGIS...")
        self.python = deps.python_interpreter()
        in_process = False
        if not self.python:
            if not deps.inprocess_pip_available():
                QMessageBox.warning(
                    self, "TopoToolbox",
                    "Could not find the Python executable used by QGIS, and "
                    "pip is not available inside QGIS.\n\n" +
                    deps.manual_install_hint())
                return
            in_process = True
            self.append("No separate python executable (normal for the "
                        "macOS QGIS.app): pip runs inside QGIS. QGIS may be "
                        "slow to respond until it finishes.")
        if deps.numpy1_mode():
            self.append(
                "QGIS ships numpy {}: it is kept (upgrading it would break "
                "GDAL and other QGIS libraries) and topotoolbox is installed "
                "in numpy-1 compatibility mode.".format(deps.numpy_version()))
        self.steps = [(in_process, args) for args in deps.pip_install_args(
            upgrade=deps.is_available(), in_process=in_process)]
        self.install_button.setEnabled(False)
        self.refresh_button.setEnabled(False)
        self._next_step()

    def _next_step(self):
        if not self.steps:
            self._done(True)
            return
        in_process, args = self.steps.pop(0)
        if in_process:
            self.append("\n$ pip " + " ".join(args) + "   (inside QGIS)\n")
            self.thread = _InProcessPip(args, self)
            self.thread.output.connect(self.append_raw)
            self.thread.done.connect(self._thread_done)
            self.thread.start()
            return
        cmd = [self.python, "-m", "pip"] + args
        self.append("\n$ " + " ".join(cmd) + "\n")
        self.process = QProcess(self)
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONIOENCODING", "utf-8")
        env.insert("PIP_DISABLE_PIP_VERSION_CHECK", "1")
        env.insert("PIP_NO_INPUT", "1")
        self.process.setProcessEnvironment(env)
        self.process.setProcessChannelMode(
            QProcess.ProcessChannelMode.MergedChannels)
        self.process.readyReadStandardOutput.connect(self._read_output)
        self.process.finished.connect(self._finished)
        self.process.errorOccurred.connect(self._error)
        self.process.start(cmd[0], cmd[1:])

    def append_raw(self, text):
        cursor = self.text.textCursor()
        cursor.movePosition(QTextCursor.MoveOperation.End)
        cursor.insertText(text)
        self.text.setTextCursor(cursor)
        self.text.ensureCursorVisible()

    def _thread_done(self, code):
        thread, self.thread = self.thread, None
        if thread is not None:
            thread.wait()
            thread.deleteLater()
        self._step_finished(code == 0)

    def _step_finished(self, ok):
        if ok:
            self._next_step()
        else:
            self.steps = []
            self._done(False)

    def _read_output(self):
        if self.process is None:
            return
        data = bytes(self.process.readAllStandardOutput().data())
        self.append(data.decode("utf-8", errors="replace"))

    def _error(self, error):
        if error == QProcess.ProcessError.FailedToStart:
            self.append("Could not start {}".format(self.python))
            self.process = None
            self.steps = []
            self._done(False)

    def _finished(self, code, status=None):
        if self.process is None:
            return
        self._read_output()
        self.process = None
        self._step_finished(code == 0)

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
        if self.thread is not None:
            QMessageBox.information(
                self, "TopoToolbox",
                "Please wait until the installation has finished.")
            return
        if self.process is not None:
            self.process.kill()
            self.process.waitForFinished(3000)
            self.process = None
        super().reject()
