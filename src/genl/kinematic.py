from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from .debye import debye_waller_prefactor
from .form_factors import ELEMENT_SYMBOLS, form_factors, read_form_factor_coefficients
from .poscar import PoscarStructure, read_poscar

R0_ANGSTROM = 2.814042735053330e-5


def matlab_round(value: float) -> int:
    return int(np.floor(value + 0.5)) if value >= 0 else int(np.ceil(value - 0.5))


@dataclass
class Layer:
    direction: int
    n: float
    filename: str | Path
    dinterface: float = 0.0
    scale: float = 1.0
    area_scale: float = 1.0
    roughness: bool = False
    sigma: float = 0.0
    bottom_strain_amplitude: float = 0.0
    bottom_strain_end: float = 0.0
    top_strain_amplitude: float = 0.0
    top_strain_end: float = 0.0
    debye_waller: float | dict[str, float] | None = None
    pre_calc_f: dict[str, Any] | None = field(default=None, repr=False)


@dataclass
class Control:
    pol: int = 0
    model: str = "kinematic"
    temperature: float = 293.0
    debye_waller_table: str = "full"


def debye_override_key(
    override: float | dict[str, float] | None,
) -> float | tuple[tuple[str, float], ...] | None:
    """Return a hashable cache key for a layer-level Debye-Waller override."""

    if override is None:
        return None
    if isinstance(override, dict):
        return tuple(sorted((str(k), float(v)) for k, v in override.items()))
    return float(override)


def resolve_layer_debye_waller(
    layer: Layer,
    element: str,
    atomic_number: int,
    temperature: float = 293.0,
    debye_waller_table: str = "full",
) -> float:
    """Resolve isotropic Debye-Waller B factor [A^2] for one element in a layer."""

    override = getattr(layer, "debye_waller", None)
    if isinstance(override, dict):
        if element in override:
            b_val = float(override[element])
            if b_val < 0.0:
                raise ValueError(f"Debye-Waller B factor for {element} must be non-negative")
            return b_val
    elif override is not None:
        b_val = float(override)
        if b_val < 0.0:
            raise ValueError("Layer Debye-Waller B factor must be non-negative")
        return b_val
    return debye_waller_prefactor(
        atomic_number,
        temperature=float(temperature),
        table=str(debye_waller_table),
    )


@dataclass
class Instrument:
    theta_m_path: int = 1
    theta_m: float = 2.0
    theta: np.ndarray | None = None


@dataclass(frozen=True)
class KinematicResult:
    refl: np.ndarray
    amplitude: np.ndarray | None = None


def calc_kinematic(
    q: np.ndarray,
    wavelength: float,
    stack: list[Layer],
    control: Control | None = None,
    instrument: Instrument | None = None,
    poscar_dir: str | Path | None = None,
    form_factor_dir: str | Path | None = None,
    *,
    absorption: bool = False,
) -> KinematicResult:
    """Calculate the GenL kinematic approximation for a stack of layers."""

    q = np.asarray(q, dtype=float)
    control = control or Control()
    instrument = instrument or Instrument()
    total_amplitude = np.zeros_like(q, dtype=complex)
    strain: dict[int, np.ndarray] = {}
    sin_theta = np.clip(np.abs(q) * wavelength / (4.0 * np.pi), 1e-12, 1.0)

    for layer_index, layer in enumerate(stack):
        pre_calc = layer.pre_calc_f
        if pre_calc is None:
            structure = read_poscar(layer.filename, poscar_dir)
            pre_calc = {"structure": structure, "elements": {}}
        else:
            structure = pre_calc["structure"]

        scaling, area, unit_cell_volume = _layer_geometry(structure, layer)
        lattice_parameter = float(np.linalg.norm(scaling))
        atom_z = structure.positions @ scaling
        f_by_atom, substrate_f, layer_f0 = _atom_form_factors(
            q,
            wavelength,
            structure,
            atom_z,
            scaling,
            pre_calc,
            layer_index == 0 or absorption,
            form_factor_dir,
            layer=layer,
            temperature=control.temperature,
            debye_waller_table=control.debye_waller_table,
        )
        n_cells = matlab_round(layer.n)
        if absorption:
            mu_layer = 2.0 * R0_ANGSTROM * wavelength * abs(float(np.imag(layer_f0))) / unit_cell_volume
            alpha_layer = mu_layer / sin_theta
        else:
            alpha_layer = None

        if layer_index == 0:
            if absorption and alpha_layer is not None:
                substrate_top_z = float(np.max(atom_z))
                sub_f = np.zeros_like(q, dtype=complex)
                for atom_idx, z_val in enumerate(atom_z):
                    atom_depth = max(0.0, substrate_top_z - float(z_val))
                    sub_f = sub_f + f_by_atom[:, atom_idx] * np.exp(1j * q * z_val) * np.exp(
                        -alpha_layer * atom_depth
                    )
                g = 4.0 * np.pi * sub_f / unit_cell_volume * lattice_parameter * R0_ANGSTROM
                s_sub = _damped_lattice_sum_down(
                    q * lattice_parameter, n_cells, alpha_layer * lattice_parameter
                )
                total_amplitude = total_amplitude - 1j * g * s_sub
                last_atom_z = substrate_top_z
            else:
                g = 4.0 * np.pi * substrate_f / unit_cell_volume * lattice_parameter * R0_ANGSTROM
                safe_q = np.where(q == 0.0, 1.0, q)
                g0 = (
                    4.0
                    * np.pi
                    * layer_f0
                    / unit_cell_volume
                    * lattice_parameter
                    * R0_ANGSTROM
                    / safe_q
                )
                layer_amplitude = _substrate_like_amplitude(
                    q, g, g0, lattice_parameter, n_cells, layer
                )
                total_amplitude = total_amplitude + layer_amplitude
                last_atom_z = n_cells * lattice_parameter + float(np.max(atom_z))
        else:
            if layer_index > 1:
                last_atom_z = float(strain[layer_index - 1][-1])
            startz = last_atom_z + layer.dinterface
            layer_amplitude, strained = _layer_amplitude(
                q,
                atom_z,
                lattice_parameter,
                n_cells,
                layer_index,
                startz,
                stack,
                f_by_atom,
                unit_cell_volume,
                alpha_layer=alpha_layer,
            )
            strain[layer_index] = strained
            if alpha_layer is not None:
                layer_thickness = max(0.0, float(np.max(strained)) - startz)
                total_amplitude = np.exp(-alpha_layer * layer_thickness) * total_amplitude + layer_amplitude
            else:
                total_amplitude = total_amplitude + layer_amplitude

        layer.pre_calc_f = pre_calc

    if np.any(q == 0.0):
        total_amplitude = np.where(q == 0.0, (1.0 + 0.0j) if absorption else (0.0 + 0.0j), total_amplitude)

    theta = instrument.theta
    if theta is None:
        theta = np.rad2deg(np.arcsin(np.clip(q * wavelength / (4.0 * np.pi), -1.0, 1.0)))

    pol_factor = np.ones_like(q, dtype=float)
    if instrument.theta_m_path == 1:
        if control.pol == 1:
            pol_factor = np.cos(np.deg2rad(theta * 2.0)) ** 2
        elif control.pol == 2:
            numerator = 1.0 + (
                np.cos(np.deg2rad(instrument.theta_m * 2.0)) ** 2
                * np.cos(np.deg2rad(theta * 2.0)) ** 2
            )
            denominator = 1.0 + np.cos(np.deg2rad(instrument.theta_m * 2.0)) ** 2
            pol_factor = numerator / denominator

    polarized_amplitude = total_amplitude * np.sqrt(pol_factor)
    intensity = np.abs(polarized_amplitude) ** 2
    return KinematicResult(refl=intensity, amplitude=polarized_amplitude)


def generate_strain(
    atom_z: np.ndarray,
    lattice_parameter: float,
    n_cells: int,
    layer_index: int,
    startz: float,
    stack: list[Layer],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pos_vector = np.zeros(n_cells * len(atom_z), dtype=float)
    f_index = np.zeros(n_cells * len(atom_z), dtype=int)
    sorted_idx = np.argsort(atom_z)
    sorted_z = atom_z[sorted_idx]

    cursor = 0
    for cell_index in range(n_cells):
        for atom_index, z_value in zip(sorted_idx, sorted_z):
            pos_vector[cursor] = z_value + lattice_parameter * cell_index
            f_index[cursor] = atom_index
            cursor += 1

    pos_vector = pos_vector - pos_vector[0] + startz
    strained_position = np.zeros_like(pos_vector)
    displacement = np.zeros_like(pos_vector)
    strained_position[0] = pos_vector[0]

    layer = stack[layer_index]
    bottom_boundary_matlab = matlab_round(layer.bottom_strain_end)
    if bottom_boundary_matlab > len(pos_vector):
        bottom_boundary_matlab = len(pos_vector)
    bottom_boundary = max(bottom_boundary_matlab - 1, 0)

    top_boundary_matlab = len(pos_vector) - matlab_round(layer.top_strain_end)
    if top_boundary_matlab <= 0:
        top_boundary_matlab = len(pos_vector)
    top_boundary = max(top_boundary_matlab - 1, 0)

    for idx in range(1, len(pos_vector)):
        delta = pos_vector[idx] - pos_vector[idx - 1]
        if idx + 1 > layer.bottom_strain_end:
            displacement[idx] = delta
        elif delta == 0:
            displacement[idx] = 0.0
        else:
            displacement[idx] = delta + layer.bottom_strain_amplitude * (
                pos_vector[bottom_boundary] - pos_vector[idx]
            )

        if idx + 1 > top_boundary_matlab:
            if delta == 0:
                displacement[idx] = 0.0
            else:
                displacement[idx] = displacement[idx] + layer.top_strain_amplitude * (
                    pos_vector[idx] - pos_vector[top_boundary]
                )

        strained_position[idx] = strained_position[idx - 1] + displacement[idx]

    return strained_position, sorted_idx, f_index


def _layer_geometry(structure: PoscarStructure, layer: Layer) -> tuple[np.ndarray, float, float]:
    area_scale = float(np.sqrt(layer.area_scale))
    axes = [structure.a1, structure.a2, structure.a3]
    direction_index = layer.direction - 1
    if direction_index not in (0, 1, 2):
        raise ValueError("Layer direction must be 1, 2, or 3")

    scaling = axes[direction_index] * layer.scale
    transverse = [axis * area_scale for idx, axis in enumerate(axes) if idx != direction_index]
    area = float(abs(np.linalg.norm(np.cross(transverse[0], transverse[1]))))
    unit_cell_volume = float(abs(np.dot(scaling, np.cross(transverse[0], transverse[1]))))
    return scaling, area, unit_cell_volume


def _atom_form_factors(
    q: np.ndarray,
    wavelength: float,
    structure: PoscarStructure,
    atom_z: np.ndarray,
    scaling: np.ndarray,
    pre_calc: dict[str, Any],
    calculate_f0_sum: bool,
    form_factor_dir: str | Path | None,
    *,
    layer: Layer | None = None,
    temperature: float = 293.0,
    debye_waller_table: str = "full",
) -> tuple[np.ndarray, np.ndarray, complex]:
    f_by_atom = np.zeros((len(q), len(atom_z)), dtype=complex)
    substrate_f = np.zeros_like(q, dtype=complex)
    layer_f0 = 0.0 + 0.0j
    safe_q = np.where(q == 0.0, 1.0, q)

    atom_cursor = 0
    for element, count in zip(structure.types, structure.type_counts):
        atomic_number = ELEMENT_SYMBOLS.index(element) + 1
        if layer is not None:
            b_factor = resolve_layer_debye_waller(
                layer,
                element,
                atomic_number,
                temperature=temperature,
                debye_waller_table=debye_waller_table,
            )
        else:
            b_factor = debye_waller_prefactor(
                atomic_number,
                temperature=temperature,
                table=debye_waller_table,
            )
        cache_key = (element, round(float(b_factor), 12), float(wavelength))
        element_cache = pre_calc["elements"].get(cache_key)
        if element_cache is None:
            f_q, _, _ = form_factors(
                q,
                read_form_factor_coefficients(atomic_number, wavelength, form_factor_dir),
                1.0,
            )
            f_q = np.where(q == 0.0, 0.0 + 0.0j, f_q * np.exp(-b_factor * (q / (4.0 * np.pi)) ** 2) / safe_q)
            f0, _, _ = form_factors(
                0.0,
                read_form_factor_coefficients(atomic_number, wavelength, form_factor_dir),
                1.0,
            )
            element_cache = {"f": f_q, "f0": f0[0]}
            pre_calc["elements"][cache_key] = element_cache

        for _ in range(int(count)):
            f_by_atom[:, atom_cursor] = element_cache["f"]
            if calculate_f0_sum:
                substrate_f = substrate_f + element_cache["f"] * np.exp(
                    1j * q * (structure.positions[atom_cursor] @ scaling)
                )
                layer_f0 = layer_f0 + element_cache["f0"]
            atom_cursor += 1

    return f_by_atom, substrate_f, layer_f0


def _damped_lattice_sum_down(
    phi: np.ndarray,
    n_cells: int,
    gamma: np.ndarray,
) -> np.ndarray:
    phi_reduced = np.mod(np.real(phi) + np.pi, 2.0 * np.pi) - np.pi + 1j * np.imag(phi)
    log_r = -gamma - 1j * phi_reduced
    result = np.empty_like(phi, dtype=complex)
    exact_one = log_r == 0.0
    other = ~exact_one
    if np.any(other):
        result[other] = np.expm1(n_cells * log_r[other]) / np.expm1(log_r[other])
    if np.any(exact_one):
        result[exact_one] = float(n_cells)
    return result


def _substrate_like_amplitude(
    q: np.ndarray,
    g: np.ndarray,
    g0: np.ndarray,
    lattice_parameter: float,
    n_cells: int,
    layer: Layer,
) -> np.ndarray:
    if layer.roughness:
        nvector, weights = _roughness_distribution(n_cells, layer.sigma)
        amplitudes = np.zeros((len(q), len(nvector)), dtype=complex)
        tally = 0.0
        for idx, (n_value, weight) in enumerate(zip(nvector, weights)):
            phase_arg = q * lattice_parameter - 2.0 * g0
            denom = 1.0 - np.exp(1j * phase_arg)
            safe_denom = np.where(denom == 0.0, 1.0, denom)
            ratio = np.where(denom == 0.0, float(n_value), (1.0 - np.exp(1j * phase_arg * n_value)) / safe_denom)
            amplitudes[:, idx] = (
                np.exp(1j * q * layer.dinterface)
                * -1j
                * g
                * ratio
            )
            amplitudes[:, idx] *= np.sqrt(weight)
            tally += np.sqrt(weight)
        return np.sum(amplitudes / tally, axis=1)

    denom = 1.0 - np.exp(1j * q * lattice_parameter)
    safe_denom = np.where(denom == 0.0, 1.0, denom)
    ratio = np.where(denom == 0.0, float(n_cells), (1.0 - np.exp(1j * q * lattice_parameter * n_cells)) / safe_denom)
    return -1j * g * ratio


def _layer_amplitude(
    q: np.ndarray,
    atom_z: np.ndarray,
    lattice_parameter: float,
    n_cells: int,
    layer_index: int,
    startz: float,
    stack: list[Layer],
    f_by_atom: np.ndarray,
    unit_cell_volume: float,
    *,
    alpha_layer: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    layer = stack[layer_index]
    if layer.roughness:
        nvector, weights = _roughness_distribution(n_cells, layer.sigma)
        amplitudes = np.zeros((len(q), len(nvector)), dtype=complex)
        tally = 0.0
        last_strain = np.array([], dtype=float)
        for idx, (n_value, weight) in enumerate(zip(nvector, weights)):
            layer_total, last_strain = _calc_f(
                q,
                atom_z,
                lattice_parameter,
                int(n_value),
                layer_index,
                startz,
                stack,
                f_by_atom,
                unit_cell_volume,
                alpha_layer=alpha_layer,
            )
            amplitudes[:, idx] = layer_total
            amplitudes[:, idx] *= np.sqrt(weight)
            tally += np.sqrt(weight)
        return np.sum(amplitudes / tally, axis=1), last_strain

    return _calc_f(
        q,
        atom_z,
        lattice_parameter,
        n_cells,
        layer_index,
        startz,
        stack,
        f_by_atom,
        unit_cell_volume,
        alpha_layer=alpha_layer,
    )


def _calc_f(
    q: np.ndarray,
    atom_z: np.ndarray,
    lattice_parameter: float,
    n_cells: int,
    layer_index: int,
    startz: float,
    stack: list[Layer],
    f_by_atom: np.ndarray,
    unit_cell_volume: float,
    *,
    alpha_layer: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    position_vector, _, f_index = generate_strain(
        atom_z, lattice_parameter, n_cells, layer_index, startz, stack
    )
    pre_factor = -1j * 4.0 * np.pi * R0_ANGSTROM * lattice_parameter / unit_cell_volume
    weighted_f = f_by_atom * pre_factor
    phase = np.exp(1j * q[:, np.newaxis] * position_vector[np.newaxis, :])
    if alpha_layer is not None:
        top_z = float(np.max(position_vector))
        atom_depth = np.maximum(0.0, top_z - position_vector)
        phase = phase * np.exp(-alpha_layer[:, np.newaxis] * atom_depth[np.newaxis, :])
    total = np.sum(
        weighted_f[:, f_index] * phase,
        axis=1,
    )
    return total, position_vector


def _roughness_distribution(n_cells: int, sigma: float) -> tuple[np.ndarray, np.ndarray]:
    nvector = np.arange(
        max(1, matlab_round(n_cells - 3.0 * sigma)),
        max(1, matlab_round(n_cells + 3.0 * sigma)) + 1,
    )
    if sigma == 0:
        weights = np.ones_like(nvector, dtype=float)
    else:
        a = 1.0 / (np.sqrt(2.0 * np.pi) * sigma)
        weights = a * np.exp(-((nvector - n_cells) ** 2) / (2.0 * sigma**2))
    return nvector, weights
