"""Smoke tests: the package imports and the pinned environment is in place."""

import importlib
import sys
from importlib import metadata
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

MODULES = [
    "tidal_rate",
    "tidal_rate.constants",
    "tidal_rate.config",
    "tidal_rate.provenance",
    "tidal_rate.timing",
    "tidal_rate.kerr.tensor",
    "tidal_rate.kerr.orbits",
    "tidal_rate.kerr.boundaries",
    "tidal_rate.transport.grid",
    "tidal_rate.transport.sink",
    "tidal_rate.transport.periodic",
    "tidal_rate.transport.dipole",
    "tidal_rate.galaxy.dehnen",
    "tidal_rate.galaxy.rates",
]


@pytest.mark.parametrize("name", MODULES)
def test_module_imports(name):
    importlib.import_module(name)


def test_python_version():
    assert sys.version_info[:2] == (3, 13)


def _pins():
    pins = {}
    for line in (REPO / "requirements.txt").read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            name, version = line.split("==")
            pins[name] = version
    return pins


@pytest.mark.parametrize("name,version", sorted(_pins().items()))
def test_pinned_versions_installed(name, version):
    assert metadata.version(name) == version


def test_transport_does_not_import_physics():
    """transport receives boundary shape functions; it must not depend on kerr or galaxy."""
    for path in (REPO / "src/tidal_rate/transport").glob("*.py"):
        text = path.read_text()
        for banned in ("tidal_rate.kerr", "tidal_rate.galaxy", "from ..kerr", "from ..galaxy"):
            assert banned not in text, f"{path.name} imports {banned}"
