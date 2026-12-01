"""
GUI subpackage for lattice_generator.

Imports are deferred so that importing this package in a headless environment
(e.g. during pytest collection) does not immediately pull in PySide6.
"""

__all__ = ["MainWindow", "launch_app"]


def __getattr__(name):
    if name in __all__:
        from lattice_generator.gui.app import MainWindow, launch_app  # noqa: F401
        return locals()[name]
    raise AttributeError(f"module 'lattice_generator.gui' has no attribute {name!r}")
