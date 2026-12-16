# -*- coding: utf-8 -*-

"""
python-sscha: the Stochastic Self-Consistent Harmonic Approximation.
"""

import os as _os

# Keep in step with meson.build and pyproject.toml.
__version__ = "1.7.0"

__all__ = ["Ensemble", "SchaMinimizer", "cli"]


def _minor(version):
    """(major, minor) of a version string such as '1.7.0' or '1.7.0.dev1'."""
    parts = str(version).split(".")
    return int(parts[0]), int("".join(c for c in parts[1] if c.isdigit()) or 0)


def _check_cellconstructor_version():
    """
    Refuse to run against a CellConstructor of a different minor release.

    python-sscha and CellConstructor are released together and only tested
    when their major.minor versions match: a mismatched pair can fail far
    from the cause, or run with silently wrong numbers. Set the environment
    variable SSCHA_SKIP_VERSION_CHECK=1 to bypass the check (development
    only).
    """
    if _os.environ.get("SSCHA_SKIP_VERSION_CHECK", "0") not in ("", "0"):
        return
    import cellconstructor
    cc_version = getattr(cellconstructor, "__version__", None)
    if cc_version is None:
        try:
            from importlib.metadata import version, PackageNotFoundError
            cc_version = version("cellconstructor")
        except Exception:
            # Not installed as a distribution (e.g. run from a source tree):
            # nothing reliable to compare.
            return
    if _minor(cc_version) != _minor(__version__):
        raise ImportError(
            "python-sscha {} requires CellConstructor {}.{}.x, but "
            "CellConstructor {} is installed. Install matching releases, "
            "e.g. pip install 'cellconstructor=={}.{}.*' (set "
            "SSCHA_SKIP_VERSION_CHECK=1 to bypass this check)."
            .format(__version__, *_minor(__version__), cc_version,
                    *_minor(__version__)))


_check_cellconstructor_version()
