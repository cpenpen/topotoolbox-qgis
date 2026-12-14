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
MIN_NUMPY = (2, 0)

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
        module = importlib.import_module("topotoolbox")
        # make sure the compiled extension modules load
        importlib.import_module("topotoolbox._grid")
    except Exception as err:  # ImportError, OSError (DLL), RuntimeError ...
        _LAST_ERROR = "{}: {}".format(type(err).__name__, err)
        raise ImportError(_LAST_ERROR) from err
    _TTB_MODULE = module
    _LAST_ERROR = None
    return module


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
    return "\n".join(lines)


def numpy_version():
    try:
        import numpy
        return numpy.__version__
    except Exception:
        return None


def python_interpreter():
    """Locate a Python executable that matches the interpreter running QGIS.

    Inside QGIS ``sys.executable`` is usually the QGIS binary itself, not
    python, so we look at the usual places and verify the candidate.
    """
    exe_names = (["python.exe", "python3.exe"] if os.name == "nt"
                 else ["python{}.{}".format(*sys.version_info[:2]),
                       "python3", "python"])
    candidates = []
    base_exe = getattr(sys, "_base_executable", None)
    for c in (sys.executable, base_exe):
        if c and os.path.basename(c).lower().startswith("python"):
            candidates.append(c)
    for prefix in {sys.exec_prefix, sys.prefix, getattr(sys, "base_prefix", "")}:
        if not prefix:
            continue
        for name in exe_names:
            candidates.append(os.path.join(prefix, name))
            candidates.append(os.path.join(prefix, "bin", name))
    exe_dir = os.path.dirname(sys.executable or "")
    for name in exe_names:
        candidates.append(os.path.join(exe_dir, name))
        candidates.append(os.path.join(exe_dir, "bin", name))
    for name in exe_names:
        found = shutil.which(name)
        if found:
            candidates.append(found)

    wanted = "{}.{}".format(*sys.version_info[:2])
    seen = set()
    for cand in candidates:
        if not cand or cand in seen or not os.path.isfile(cand):
            continue
        seen.add(cand)
        try:
            out = subprocess.run(
                [cand, "-c",
                 "import sys;print('%d.%d' % sys.version_info[:2])"],
                capture_output=True, text=True, timeout=30,
                **_no_window_kwargs())
        except Exception:
            continue
        if out.returncode == 0 and out.stdout.strip() == wanted:
            return cand
    return None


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


def pip_command(python_exe, include_optional=True, upgrade=False):
    """Return the pip command line used to install the dependencies."""
    cmd = [python_exe, "-m", "pip", "install", "--disable-pip-version-check",
           "--upgrade-strategy", "only-if-needed", "--prefer-binary"]
    if upgrade:
        cmd.append("--upgrade")
    if not _in_virtualenv() and not _site_packages_writable():
        cmd.append("--user")
        if _externally_managed():
            # Linux distribution python (PEP 668).  Only the user site is
            # touched; the system packages stay untouched.
            cmd.append("--break-system-packages")
    cmd.append(PIP_PACKAGE)
    if include_optional:
        cmd.extend(OPTIONAL_PACKAGES)
    return cmd


def manual_install_hint():
    """Text shown to the user when the automatic installation is impossible."""
    if os.name == "nt":
        return ("Open the 'OSGeo4W Shell' (Start menu > QGIS) and run:\n"
                "    python -m pip install topotoolbox opensimplex\n"
                "then restart QGIS.")
    if sys.platform == "darwin":
        return ("Open a terminal and run (adapt the path to your QGIS.app):\n"
                "    /Applications/QGIS.app/Contents/MacOS/bin/python3 -m pip "
                "install --user topotoolbox opensimplex\n"
                "then restart QGIS.")
    return ("Open a terminal and run, with the python used by QGIS:\n"
            "    python3 -m pip install --user topotoolbox opensimplex\n"
            "(add --break-system-packages on Debian/Ubuntu system python), "
            "then restart QGIS.")
