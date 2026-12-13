"""Python core routines for GenL scattering simulations."""

from importlib.metadata import PackageNotFoundError, version

from .cif import read_cif, write_cif
from .convolution import gauss_conv, pad_edge
from .crystal import ProjectedStructure, project_structure, write_genl_projection
from .debye import (
    debye_waller_from_debye_temp,
    debye_waller_info,
    debye_waller_prefactor,
)
from .form_factors import (
    ELEMENT_SYMBOLS,
    FormFactorCoefficients,
    form_factors,
    read_form_factor_coefficients,
)
from .kinematic import Control, Instrument, KinematicResult, Layer, calc_kinematic
from .dynamic import (
    DynamicResult,
    DynamicWorkspace,
    build_dynamic_density_profile,
    build_plane_density_profile,
    calc_dynamic_density,
    roughness_distribution,
    validate_density_sampling,
)
from .poscar import PoscarStructure, read_poscar, read_structure
from .stack import STACK_FORMAT, STACK_VERSION, StackDefinition, StackModel

try:
    __version__ = version("genl")
except PackageNotFoundError:  # pragma: no cover - fallback when running uninstalled
    __version__ = "0.1.0"

__all__ = [
    "__version__",
    "Control",
    "DynamicResult",
    "DynamicWorkspace",
    "ELEMENT_SYMBOLS",
    "FormFactorCoefficients",
    "Instrument",
    "KinematicResult",
    "Layer",
    "PoscarStructure",
    "ProjectedStructure",
    "STACK_FORMAT",
    "STACK_VERSION",
    "StackDefinition",
    "StackModel",
    "build_dynamic_density_profile",
    "build_plane_density_profile",
    "calc_kinematic",
    "calc_dynamic_density",
    "debye_waller_from_debye_temp",
    "debye_waller_info",
    "debye_waller_prefactor",
    "form_factors",
    "gauss_conv",
    "pad_edge",
    "project_structure",
    "read_cif",
    "read_form_factor_coefficients",
    "read_poscar",
    "read_structure",
    "roughness_distribution",
    "validate_density_sampling",
    "write_cif",
    "write_genl_projection",
]
