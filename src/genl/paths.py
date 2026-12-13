from __future__ import annotations

from importlib.resources import files
import os
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]


def _resolve_data_root() -> Path:
    checkout_data = REPOSITORY_ROOT / "data"
    try:
        resource_root = Path(str(files("genl._data")))
        if (resource_root / "form_factors" / "ASF.DAT").is_file():
            return resource_root
    except (ModuleNotFoundError, TypeError, ValueError):
        pass
    return checkout_data


DATA_ROOT = _resolve_data_root()
ASSETS_DIR = DATA_ROOT / "assets"
LOGO_PATH = ASSETS_DIR / "GenL_Logo.png"
EXAMPLE_DATA_DIR = DATA_ROOT / "examples"
FORM_FACTOR_DIR = DATA_ROOT / "form_factors"
STRUCTURE_DIR = DATA_ROOT / "structures"
STACK_DIR = DATA_ROOT / "stacks"

USER_DATA_DIR = Path.home() / ".genl"
USER_STRUCTURE_DIR = USER_DATA_DIR / "structures"


def get_data_dir(subdir: str = "") -> Path:
    """Return a bundled GenL data directory path."""

    return DATA_ROOT / subdir if subdir else DATA_ROOT


def writable_structure_save_dir() -> Path:
    """Return a writable directory for user-saved crystal structures."""

    if STRUCTURE_DIR.is_dir() and os.access(STRUCTURE_DIR, os.W_OK):
        return STRUCTURE_DIR
    USER_STRUCTURE_DIR.mkdir(parents=True, exist_ok=True)
    return USER_STRUCTURE_DIR
