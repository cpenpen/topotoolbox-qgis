# -*- coding: utf-8 -*-
"""Detection and installation of the Python dependencies of the plugin.

The plugin itself only needs QGIS.  The algorithms need the ``topotoolbox``
package from PyPI (https://pypi.org/project/topotoolbox/), which pulls in
numpy>=2, scipy, matplotlib, rasterio, geopandas, shapely and clarabel.

Nothing in this module imports topotoolbox at plugin load time: the import is
attempted lazily, so QGIS starts normally even when it is missing.
"""

import importlib
import os
import shutil
import site
import subprocess
import sys
import sysconfig

PIP_PACKAGE = "topotoolbox"
OPTIONAL_PACKAGES = ["opensimplex"]  # only needed by "Generate random DEM"
# Run-time requirements of topotoolbox (from its package metadata).  They are
# listed explicitly for the "numpy 1 compatibility" installation, where
# topotoolbox itself is installed with --no-deps.
TTB_REQUIREMENTS = ["matplotlib", "scipy", "rasterio", "geopandas", "shapely",
                    "clarabel", "cmocean"]
# topotoolbox declares numpy>=2.  Its only numpy-2-only feature is the
# ``numpy.bool`` alias, which this plugin provides on numpy 1.24 - 1.26 so
# that QGIS builds shipping numpy 1 (e.g. QGIS 3.44 for macOS) keep their own
# numpy: upgrading it would break GDAL, rasterio, scipy ... inside QGIS.
MIN_NUMPY = (1, 24)
# Python versions for which topotoolbox publishes binary wheels on PyPI.
MIN_PYTHON = (3, 10)
WHEEL_PYTHONS = ((3, 11), (3, 12), (3, 13))

_TTB_MODULE = None
_LAST_ERROR = None


def _version_tuple(text):
    parts = []
    for piece in str(text).split("."):
        digits = ""
        for ch in piece:
            if ch.isdigit():
                digits += ch
            else:
                break
        if not digits:
            break
        parts.append(int(digits))
    return tuple(parts)


def _ensure_user_site_on_path():
    """Make packages installed with ``pip install --user`` importable now."""
    try:
        user_site = site.getusersitepackages()
    except Exception:  # pragma: no cover - very unusual interpreters
        return
    if user_site and os.path.isdir(user_site) and user_site not in sys.path:
        site.addsitedir(user_site)


def topotoolbox_module(reload_attempt=False):
    """Return the imported ``topotoolbox`` module or raise ImportError.

    A successful import is cached.  A failed import is *not* cached, so that
    the algorithms become usable as soon as the package has been installed.
    """
    global _TTB_MODULE, _LAST_ERROR
    if _TTB_MODULE is not None:
        return _TTB_MODULE
    _ensure_user_site_on_path()
    importlib.invalidate_caches()
    try:
        import numpy  # noqa: F401
        if _version_tuple(numpy.__version__) < MIN_NUMPY:
            raise ImportError(
                "numpy {} is too old: topotoolbox needs numpy >= 2.0".format(
                    numpy.__version__))
        _numpy1_compat(numpy)
        module = importlib.import_module("topotoolbox")
        # make sure the compiled extension modules load
        importlib.import_module("topotoolbox._grid")
    except Exception as err:  # ImportError, OSError (DLL), RuntimeError ...
        _LAST_ERROR = "{}: {}".format(type(err).__name__, err)
        raise ImportError(_LAST_ERROR) from err
    _TTB_MODULE = module
    _LAST_ERROR = None
    return module


def _numpy1_compat(numpy):
    """Provide the ``numpy.bool`` alias (added in numpy 2) on numpy 1.x."""
    if _version_tuple(numpy.__version__) >= (2,):
        return
    try:
        numpy.bool  # noqa: B018
    except AttributeError:
        numpy.bool = numpy.bool_


def is_available():
    try:
        topotoolbox_module()
        return True
    except ImportError:
        return False


def last_error():
    return _LAST_ERROR


def status_report():
    """Human readable status of every dependency (used in the dialog)."""
    lines = ["Python: {} ({})".format(sys.version.split()[0], sys.executable)]
    for name in ["numpy", "scipy", "matplotlib", "rasterio", "geopandas",
                 "shapely", "clarabel", "topotoolbox", "opensimplex"]:
        try:
            mod = importlib.import_module(name)
            version = getattr(mod, "__version__", None)
            if version is None:
                try:
                    from importlib.metadata import version as _v
                    version = _v(name)
                except Exception:
                    version = "?"
            lines.append("  OK       {} {}".format(name, version))
        except Exception as err:
            optional = " (optional)" if name in OPTIONAL_PACKAGES else ""
            lines.append("  MISSING  {}{}  [{}]".format(
                name, optional, type(err).__name__))
    problem = python_problem()
    if problem:
        lines.append("\n" + problem)
    if numpy1_mode():
        lines.append("\nnumpy 1 detected: topotoolbox runs in numpy-1 "
                     "compatibility mode (QGIS's numpy is kept).")
    return "\n".join(lines)


def numpy_version():
    try:
        import numpy
        return numpy.__version__
    except Exception:
        return None


def numpy1_mode():
    """True when QGIS ships numpy 1.x: keep it and install around it."""
    npv = numpy_version()
    return bool(npv) and _version_tuple(npv) < (2,)


def python_problem():
    """Return a message when topotoolbox cannot be installed for this Python.

    ``None`` means the version is fine.
    """
    ver = sys.version_info[:2]
    text = "{}.{}".format(*ver)
    if ver < MIN_PYTHON:
        return ("QGIS runs Python {}, but topotoolbox needs Python 3.10 or "
                "newer (binary packages exist for Python 3.11 - 3.13).\n"
                "Please install a more recent QGIS build.{}".format(
                    text, _platform_advice()))
    if ver not in WHEEL_PYTHONS:
        return ("QGIS runs Python {}. topotoolbox publishes ready-made "
                "packages only for Python 3.11 - 3.13, so pip would have to "
                "compile it from source (a C compiler is needed).".format(
                    text))
    return None


def _platform_advice():
    if sys.platform == "darwin":
        return ("\\nOn macOS, the QGIS installers from qgis.org based on the "
                "new build system (Python 3.11 or newer) work, and so does "
                "QGIS installed with conda (conda-forge).")
    return ""


def _is_macos_app_bundle():
    return sys.platform == "darwin" and ".app/Contents" in (
        sys.executable or "") + sys.prefix


_PY_CACHE = []


def python_interpreter():
    """Cached :func:`find_python_interpreter`."""
    if not _PY_CACHE:
        _PY_CACHE.append(find_python_interpreter())
    return _PY_CACHE[0]


def find_python_interpreter():
    """Locate a Python executable that matches the interpreter running QGIS.

    Inside QGIS ``sys.executable`` is usually the QGIS binary itself, not
    python, so we look at the usual places and verify the candidate.
    Returns ``None`` when no matching executable exists (for example in the
    macOS QGIS.app bundles that only embed Python as a library); the
    dependency dialog then runs pip inside QGIS instead.
    """
    major_minor = "{}.{}".format(*sys.version_info[:2])
    exe_names = (["python.exe", "python3.exe"] if os.name == "nt"
                 else ["python" + major_minor, "python3", "python"])
    candidates = []
    base_exe = getattr(sys, "_base_executable", None)
    for c in (sys.executable, base_exe):
        if c and os.path.basename(c).lower().startswith("python"):
            candidates.append(c)
    exe_dir = os.path.dirname(sys.executable or "")
    dirs = [sys.exec_prefix, sys.prefix, getattr(sys, "base_prefix", ""),
            exe_dir]
    if sys.platform == "darwin":
        # QGIS.app/Contents/MacOS/QGIS -> QGIS.app/Contents/...
        contents = os.path.dirname(exe_dir)
        dirs += [os.path.join(contents, "MacOS"),
                 os.path.join(contents, "Frameworks"),
                 os.path.join(contents, "Resources", "python"),
                 os.path.join(contents, "Frameworks", "Python.framework",
                              "Versions", major_minor)]
    for prefix in dirs:
        if not prefix:
            continue
        for name in exe_names:
            candidates.append(os.path.join(prefix, name))
            candidates.append(os.path.join(prefix, "bin", name))
    if not _is_macos_app_bundle():
        # A python found on PATH is only trusted outside the macOS app bundle
        # (it would be e.g. Homebrew's python, installing elsewhere).
        for name in exe_names:
            found = shutil.which(name)
            if found:
                candidates.append(found)

    probe = ("import sys;print('%d.%d' % sys.version_info[:2]);"
             "print(sys.prefix)")
    seen = set()
    for cand in candidates:
        if not cand or cand in seen or not os.path.isfile(cand):
            continue
        seen.add(cand)
        try:
            out = subprocess.run(
                [cand, "-c", probe], capture_output=True, text=True,
                timeout=60, **_no_window_kwargs())
        except Exception:
            continue
        lines = out.stdout.strip().splitlines()
        if out.returncode != 0 or not lines or lines[0] != major_minor:
            continue
        if (_is_macos_app_bundle() and len(lines) > 1 and
                os.path.realpath(lines[1]) != os.path.realpath(sys.prefix)):
            continue
        return cand
    return None


def inprocess_pip_available():
    try:
        importlib.import_module("pip._internal.cli.main")
        return True
    except Exception:
        return False


def _no_window_kwargs():
    if os.name == "nt":
        return {"creationflags": 0x08000000}  # CREATE_NO_WINDOW
    return {}


def _site_packages_writable():
    try:
        purelib = sysconfig.get_paths()["purelib"]
    except Exception:
        return False
    return os.access(purelib, os.W_OK)


def _externally_managed():
    try:
        stdlib = sysconfig.get_paths()["stdlib"]
    except Exception:
        return False
    return os.path.isfile(os.path.join(stdlib, "EXTERNALLY-MANAGED"))


def _in_virtualenv():
    return getattr(sys, "base_prefix", sys.prefix) != sys.prefix


def _is_conda():
    return os.path.isdir(os.path.join(sys.prefix, "conda-meta"))


def _use_user_site():
    if _in_virtualenv():
        return False
    if _is_conda():
        return not _site_packages_writable()
    if sys.platform == "darwin":
        # Never write into the signed QGIS.app bundle: macOS may refuse it
        # ("Operation not permitted") and it breaks the code signature.
        return True
    return not _site_packages_writable()


def pip_install_args(upgrade=False, in_process=False):
    """Return the list of ``pip`` argument lists to run, in order.

    The arguments start with ``install`` (no ``python -m pip`` prefix).
    """
    base = ["install", "--disable-pip-version-check", "--no-color",
            "--progress-bar", "off", "--prefer-binary",
            "--upgrade-strategy", "only-if-needed"]
    if in_process:
        # Building from source would start sys.executable (QGIS itself).
        base += ["--only-binary", ":all:"]
    if _use_user_site():
        base.append("--user")
        if _externally_managed():
            # Linux distribution python (PEP 668).  Only the user site is
            # touched; the system packages stay untouched.
            base.append("--break-system-packages")
    if upgrade:
        base.append("--upgrade")
    if numpy1_mode():
        npv = ".".join(str(v) for v in _version_tuple(numpy_version())[:3])
        return [base + ["numpy==" + npv] + TTB_REQUIREMENTS +
                OPTIONAL_PACKAGES,
                base + ["--no-deps", PIP_PACKAGE]]
    return [base + [PIP_PACKAGE] + OPTIONAL_PACKAGES]


def pip_command(python_exe, include_optional=True, upgrade=False):
    """Single pip command line (kept for messages and backwards use)."""
    args = pip_install_args(upgrade=upgrade)[-1 if numpy1_mode() else 0]
    if not include_optional:
        args = [a for a in args if a not in OPTIONAL_PACKAGES]
    return [python_exe, "-m", "pip"] + args


_NOISE = ("--no-color", "--disable-pip-version-check")
_NOISE_PAIRS = ("--progress-bar", "--upgrade-strategy")


def _short(args):
    """pip arguments without the cosmetic options, for messages."""
    out, skip = [], False
    for a in args:
        if skip:
            skip = False
        elif a in _NOISE_PAIRS:
            skip = True
        elif a not in _NOISE:
            out.append(a)
    return out


def manual_commands_text(python=None):
    """pip commands for the user to run by hand (terminal)."""
    py = python or python_interpreter() or (
        "python" if os.name == "nt" else "python3")
    quote = '"{}"' if os.name == "nt" else "'{}'"
    return "\n".join(
        "    " + " ".join([py, "-m", "pip"] + [
            quote.format(a) if any(c in a for c in "=<>:") else a
            for a in _short(args)])
        for args in pip_install_args())


def console_commands_text():
    """Code for the QGIS Python Console (works when no python exists)."""
    lines = ["from pip._internal.cli.main import main as pip"]
    for args in pip_install_args(in_process=True):
        lines.append("pip({!r})".format(_short(args)))
    return "\n".join(lines)


def manual_install_hint():
    """Text shown to the user when the automatic installation is impossible."""
    problem = python_problem()
    if problem and sys.version_info[:2] < MIN_PYTHON:
        return problem
    if os.name == "nt":
        return ("Open the 'OSGeo4W Shell' (Start menu > QGIS) and run:\n" +
                manual_commands_text(python="python") +
                "\nthen restart QGIS.")
    if sys.platform == "darwin" and _is_macos_app_bundle():
        return ("Open QGIS > Plugins > Python Console and run these lines:\n" +
                console_commands_text() +
                "\nthen restart QGIS.")
    return ("Open a terminal and run, with the python used by QGIS:\n" +
            manual_commands_text() + "\nthen restart QGIS.")


def run_pip_in_process(args, write):
    """Run pip inside the QGIS Python interpreter; return the exit code.

    Used when QGIS has no separate python executable (macOS app bundles).
    ``write`` receives the text pip prints.  Must not be called while another
    pip run is active.
    """
    import contextlib
    import io
    import logging

    class _Writer(io.TextIOBase):
        def writable(self):
            return True

        def isatty(self):
            return False

        def write(self, text):
            # drop the noise of pip's in-process import guard (pip >= 26)
            if text and "Unsafe import of" not in text:
                write(text)
            return len(text)

    root = logging.getLogger()
    saved_handlers, saved_level = list(root.handlers), root.level
    # Recent pip versions keep an import audit hook alive after an in-process
    # install that logs "Unsafe import ..." for every later import; that
    # logger is silenced again below once pip has returned.
    guard_logger = logging.getLogger("pip._internal.commands.install")
    guard_logger.setLevel(logging.NOTSET)
    saved_env = {k: os.environ.get(k) for k in
                 ("PIP_NO_INPUT", "PIP_DISABLE_PIP_VERSION_CHECK")}
    os.environ["PIP_NO_INPUT"] = "1"
    os.environ["PIP_DISABLE_PIP_VERSION_CHECK"] = "1"
    writer = _Writer()
    try:
        with contextlib.redirect_stdout(writer), \
                contextlib.redirect_stderr(writer):
            from pip._internal.cli.main import main as pip_main
            code = pip_main(list(args))
    except SystemExit as err:
        code = err.code if isinstance(err.code, int) else 1
    except BaseException as err:  # noqa: B902 - report anything
        write("\n{}: {}\n".format(type(err).__name__, err))
        code = 1
    finally:
        for handler in list(root.handlers):
            if handler not in saved_handlers:
                root.removeHandler(handler)
        root.setLevel(saved_level)
        guard_logger.setLevel(logging.ERROR)
        for key, value in saved_env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    importlib.invalidate_caches()
    _ensure_user_site_on_path()
    return code or 0
