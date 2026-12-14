from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
import os
from pathlib import Path
import threading

import numpy as np

from .debye import debye_waller_prefactor
from .form_factors import ELEMENT_SYMBOLS, read_form_factor_coefficients
from .kinematic import (
    Control,
    Instrument,
    Layer,
    debye_override_key,
    generate_strain,
    matlab_round,
    resolve_layer_debye_waller,
)
from .poscar import PoscarStructure, read_poscar

R0_ANGSTROM = 2.814042735053330e-5
_MAX_ROUGHNESS_REALIZATIONS = 125
_NUMBA_LOCK = threading.Lock()

try:
    from numba import njit, prange
except ImportError:  # pragma: no cover - depends on optional dependency
    njit = None
    prange = range


def roughness_distribution(n_planes: float, sigma: float) -> tuple[np.ndarray, np.ndarray]:
    """Discrete Gaussian thickness distribution centered at rounded ``n_planes``."""

    center = max(1, matlab_round(n_planes))
    if sigma <= 0:
        return np.array([center]), np.array([1.0])
    n_values = np.arange(
        max(1, matlab_round(center - 3.0 * sigma)),
        max(1, matlab_round(center + 3.0 * sigma)) + 1,
    )
    weights = np.exp(-((n_values - center) ** 2) / (2.0 * sigma**2))
    weights = weights / np.sum(weights)
    return n_values, weights


@dataclass(frozen=True)
class DynamicResult:
    refl: np.ndarray
    z: np.ndarray
    rho_e: np.ndarray
    amplitude_s: np.ndarray | None = None
    amplitude_p: np.ndarray | None = None
    diagnostics: dict[str, float | str | bool] = field(default_factory=dict)


@dataclass(frozen=True)
class _AtomicDensityKernel:
    dx: float
    primitive: np.ndarray
    support: float


@dataclass(frozen=True)
class _PreparedMaterial:
    structure: PoscarStructure
    kernels: tuple[_AtomicDensityKernel, ...] = ()


@dataclass
class _SubstrateState:
    dz: float
    vacuum_slices: int
    substrate_end: int
    rho_prefix: np.ndarray
    rho_0r: np.ndarray
    rho_1r: np.ndarray
    transfer_pair: np.ndarray | None = None
    reflection_pair: np.ndarray | None = None


@dataclass
class DynamicWorkspace:
    """Reusable material and substrate work for repeated dynamic evaluations."""

    materials: dict[tuple[object, ...], _PreparedMaterial] = field(default_factory=dict)
    atomic_kernels: dict[tuple[object, ...], _AtomicDensityKernel] = field(default_factory=dict)
    substrate_key: tuple[object, ...] | None = None
    substrate_state: _SubstrateState | None = None
    material_builds: int = 0
    substrate_builds: int = 0
    substrate_transfer_builds: int = 0
    substrate_reflection_builds: int = 0


def validate_density_sampling(period: float, slices: int, max_q0: float) -> float:
    if period <= 0:
        raise ValueError("density sampling period must be positive")
    if slices < 2:
        raise ValueError("density slices must be at least 2")
    if max_q0 <= 0:
        raise ValueError("density Q max must be positive")
    nyquist = np.pi * slices / period
    if max_q0 >= nyquist:
        raise ValueError(
            f"density Q max ({max_q0:.6g} 1/A) must be below the "
            f"grid Nyquist limit ({nyquist:.6g} 1/A)"
        )
    return nyquist


def _build_density_components(
    wavelength: float,
    stack: list[Layer],
    *,
    poscar_dir: str | Path | None = None,
    form_factor_dir: str | Path | None = None,
    vacuum_thick: float = 5.0,
    slices: int = 50,
    max_q0: float = 30.0,
    workspace: DynamicWorkspace | None = None,
    density_tail_tol: float = 1e-10,
    density_internal_dq: float = 0.01,
    density_auto_vacuum: bool = True,
    q: np.ndarray | None = None,
    temperature: float = 293.0,
    debye_waller_table: str = "full",
) -> tuple[np.ndarray, np.ndarray, _SubstrateState, dict[str, float | str | bool]]:
    if len(stack) < 1:
        raise ValueError("dynamic density calculation expects at least one layer")
    if slices < 2:
        raise ValueError("density slices must be at least 2")
    if max_q0 <= 0:
        raise ValueError("density Q max must be positive")
    if not 0.0 < density_tail_tol < 1.0:
        raise ValueError("density_tail_tol must lie between 0 and 1")
    if density_internal_dq <= 0:
        raise ValueError("density_internal_dq must be positive")

    q_arr = np.empty(0, dtype=np.float64) if q is None else np.ascontiguousarray(q, dtype=np.float64)
    q_data_max = float(np.max(np.abs(q_arr))) if q_arr.size else 0.0
    q_physical_max = 4.0 * np.pi / wavelength
    density_qpass = max(q_data_max, q_physical_max)
    if density_qpass >= max_q0:
        raise ValueError(
            "density Q max must exceed both the calculated Q range and 4*pi/wavelength "
            f"({density_qpass:.6g} 1/A required)"
        )

    prepared = [
        _prepare_layer(
            layer,
            wavelength,
            poscar_dir,
            form_factor_dir,
            workspace,
            density_qpass=density_qpass,
            density_qstop=max_q0,
            density_tail_tol=density_tail_tol,
            density_internal_dq=density_internal_dq,
            temperature=temperature,
            debye_waller_table=debye_waller_table,
        )
        for layer in stack
    ]
    validate_density_sampling(float(prepared[0]["lat_par"]), slices, max_q0)

    strain_positions: dict[int, np.ndarray] = {}
    sorted_indices: dict[int, np.ndarray] = {}
    last_atom_z = prepared[0]["lat_par"] * 2.0 + float(np.max(prepared[0]["z_s"]))
    for idx in range(1, len(stack)):
        layer = stack[idx]
        startz = last_atom_z + layer.dinterface
        positions, sorted_idx, _ = generate_strain(
            prepared[idx]["z_s"],
            prepared[idx]["lat_par"],
            matlab_round(layer.n),
            idx,
            startz,
            stack,
        )
        strain_positions[idx] = positions
        sorted_indices[idx] = sorted_idx
        last_atom_z = float(np.max(positions))

    if len(stack) == 1:
        totthick = float(last_atom_z)
    else:
        totthick = float(max(strain_positions[len(stack) - 1]))
    substrate = prepared[0]
    dz = float(substrate["lat_par"]) / slices
    max_support = max(
        (kernel.support for layer in prepared for kernel in layer["kernels"]),
        default=0.0,
    )
    effective_vacuum = (
        max(vacuum_thick, max_support + 2.0 * dz)
        if density_auto_vacuum
        else vacuum_thick
    )
    substrate_key = _substrate_cache_key(
        q_arr,
        wavelength,
        stack[0],
        poscar_dir,
        form_factor_dir,
        effective_vacuum,
        slices,
        max_q0,
        density_tail_tol,
        density_internal_dq,
        temperature=temperature,
        debye_waller_table=debye_waller_table,
    )
    if (
        workspace is not None
        and workspace.substrate_key == substrate_key
        and workspace.substrate_state is not None
    ):
        substrate_state = workspace.substrate_state
    else:
        substrate_state = _build_substrate_state(
            substrate, effective_vacuum, slices
        )
        if workspace is not None:
            workspace.substrate_key = substrate_key
            workspace.substrate_state = substrate_state
            workspace.substrate_builds += 1

    dz = substrate_state.dz
    vacuum_slices = substrate_state.vacuum_slices
    vacuum_thick_exact = dz * vacuum_slices
    z = np.arange(-vacuum_thick_exact, totthick + vacuum_thick_exact + dz * 0.5, dz)
    rho_e = np.zeros_like(z, dtype=complex)
    prefix_length = min(len(rho_e), len(substrate_state.rho_prefix))
    rho_e[:prefix_length] = substrate_state.rho_prefix[:prefix_length]

    for idx in range(1, len(stack)):
        layer_data = prepared[idx]
        positions = strain_positions[idx]
        sorted_idx = sorted_indices[idx]
        for atom_counter, pos_z in enumerate(positions):
            form_factor_idx = sorted_idx[atom_counter % len(sorted_idx)]
            _add_atom_density_analytic(
                rho_e,
                z,
                pos_z,
                float(layer_data["area"]),
                layer_data["kernels"][form_factor_idx],
                dz,
            )

    diagnostics: dict[str, float | str | bool] = {
        "density_method": "analytic",
        "density_qpass": density_qpass,
        "density_qstop": max_q0,
        "density_tail_tol": density_tail_tol,
        "density_internal_dq": density_internal_dq,
        "vacuum_thickness_requested": vacuum_thick,
        "vacuum_thickness_used": vacuum_thick_exact,
        "vacuum_was_extended": vacuum_thick_exact > vacuum_thick + dz / 2.0,
        "max_atom_support": max_support,
        "nyquist_q": np.pi / dz,
    }
    return z, rho_e, substrate_state, diagnostics


def _roughness_realizations(
    stack: list[Layer],
) -> list[tuple[float, list[Layer]]]:
    rough_indices = [
        idx
        for idx, layer in enumerate(stack)
        if layer.roughness and layer.sigma > 0.0
    ]
    if not rough_indices:
        return [(1.0, stack)]
    if 0 in rough_indices and stack[0].n > 1000:
        raise ValueError(
            "Thickness roughness on a semi-infinite substrate is not supported; "
            "apply interfacial roughness instead"
        )
    distributions = [
        roughness_distribution(stack[idx].n, stack[idx].sigma)
        for idx in rough_indices
    ]
    total_realizations = 1
    for n_values, _weights in distributions:
        total_realizations *= len(n_values)
    if total_realizations > _MAX_ROUGHNESS_REALIZATIONS:
        raise ValueError(
            f"Too many thickness-roughness realizations ({total_realizations}); "
            "reduce sigma or the number of simultaneously rough layers"
        )

    realizations: list[tuple[float, list[Layer]]] = []
    for combo in product(
        *(zip(n_values, weights) for n_values, weights in distributions)
    ):
        weight = 1.0
        modified = list(stack)
        for layer_idx, (n_value, layer_weight) in zip(rough_indices, combo):
            weight *= float(layer_weight)
            src = stack[layer_idx]
            modified[layer_idx] = Layer(
                direction=src.direction,
                n=float(n_value),
                filename=src.filename,
                dinterface=src.dinterface,
                scale=src.scale,
                area_scale=src.area_scale,
                roughness=False,
                sigma=0.0,
                bottom_strain_amplitude=src.bottom_strain_amplitude,
                bottom_strain_end=src.bottom_strain_end,
                top_strain_amplitude=src.top_strain_amplitude,
                top_strain_end=src.top_strain_end,
                debye_waller=src.debye_waller,
                pre_calc_f=src.pre_calc_f,
            )
        realizations.append((weight, modified))
    return realizations


def build_dynamic_density_profile(
    wavelength: float,
    stack: list[Layer],
    *,
    poscar_dir: str | Path | None = None,
    form_factor_dir: str | Path | None = None,
    vacuum_thick: float = 5.0,
    slices: int = 50,
    max_q0: float = 30.0,
    workspace: DynamicWorkspace | None = None,
    density_tail_tol: float = 1e-10,
    density_internal_dq: float = 0.01,
    density_auto_vacuum: bool = True,
    q_data_max: float = 0.0,
    temperature: float = 293.0,
    debye_waller_table: str = "full",
) -> tuple[np.ndarray, np.ndarray, dict[str, float | str | bool]]:
    """Build the smooth analytic electron density profile ``(z, rho_e)`` for a stack."""

    q_ref = np.array([q_data_max], dtype=np.float64) if q_data_max > 0.0 else None
    realizations = _roughness_realizations(stack)
    if len(realizations) == 1:
        _w, single_stack = realizations[0]
        z, rho_e, _state, diagnostics = _build_density_components(
            wavelength,
            single_stack,
            poscar_dir=poscar_dir,
            form_factor_dir=form_factor_dir,
            vacuum_thick=vacuum_thick,
            slices=slices,
            max_q0=max_q0,
            workspace=workspace,
            density_tail_tol=density_tail_tol,
            density_internal_dq=density_internal_dq,
            density_auto_vacuum=density_auto_vacuum,
            q=q_ref,
            temperature=temperature,
            debye_waller_table=debye_waller_table,
        )
        return z, rho_e, diagnostics

    profiles: list[tuple[float, np.ndarray, np.ndarray, dict[str, float | str | bool]]] = []
    for weight, single_stack in realizations:
        z_i, rho_i, _state, diag_i = _build_density_components(
            wavelength,
            single_stack,
            poscar_dir=poscar_dir,
            form_factor_dir=form_factor_dir,
            vacuum_thick=vacuum_thick,
            slices=slices,
            max_q0=max_q0,
            workspace=workspace,
            density_tail_tol=density_tail_tol,
            density_internal_dq=density_internal_dq,
            density_auto_vacuum=density_auto_vacuum,
            q=q_ref,
            temperature=temperature,
            debye_waller_table=debye_waller_table,
        )
        profiles.append((weight, z_i, rho_i, diag_i))

    longest = max(profiles, key=lambda item: len(item[1]))
    z_out = longest[1]
    rho_out = np.zeros_like(longest[2])
    for weight, _z_i, rho_i, _diag in profiles:
        rho_out[: len(rho_i)] += weight * rho_i
    return z_out, rho_out, longest[3]


def build_plane_density_profile(
    positions: np.ndarray,
    atomic_number: int,
    wavelength: float,
    planar_density: float,
    debye_waller_coeff: float,
    *,
    dz: float = 0.05,
    vacuum_thick: float = 5.0,
    max_q0: float = 30.0,
    form_factor_dir: str | Path | None = None,
    workspace: DynamicWorkspace | None = None,
    density_tail_tol: float = 1e-10,
    density_internal_dq: float = 0.01,
    q_data_max: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Build an analytic 1D electron density profile for discrete atomic planes."""

    positions = np.asarray(positions, dtype=float)
    if positions.size == 0 or planar_density <= 0.0:
        return np.array([0.0]), np.array([0.0 + 0.0j])
    q_physical_max = 4.0 * np.pi / wavelength
    density_qpass = max(float(q_data_max), q_physical_max)
    if density_qpass >= max_q0:
        max_q0 = density_qpass * 1.25
    form_factor_path = (
        None if form_factor_dir is None else str(Path(form_factor_dir).resolve())
    )
    kernel_key = (
        int(atomic_number),
        float(wavelength),
        float(density_qpass),
        float(max_q0),
        float(density_tail_tol),
        float(density_internal_dq),
        float(abs(debye_waller_coeff)),
        form_factor_path,
    )
    kernel = None if workspace is None else workspace.atomic_kernels.get(kernel_key)
    if kernel is None:
        coefficients = read_form_factor_coefficients(
            atomic_number, wavelength, form_factor_dir
        )
        kernel = _build_atomic_density_kernel(
            coefficients.a[0],
            coefficients.b[0],
            float(coefficients.c[0]),
            float(coefficients.f_1[0]),
            float(coefficients.f_2[0]),
            float(abs(debye_waller_coeff)),
            density_qpass,
            max_q0,
            density_tail_tol,
            density_internal_dq,
        )
        if workspace is not None:
            workspace.atomic_kernels[kernel_key] = kernel

    pad = max(vacuum_thick, kernel.support + 2.0 * dz)
    z = np.arange(float(np.min(positions)) - pad, float(np.max(positions)) + pad + dz * 0.5, dz)
    rho_e = np.zeros_like(z, dtype=complex)
    area = 1.0 / float(planar_density)
    for pos_z in positions:
        _add_atom_density_analytic(rho_e, z, float(pos_z), area, kernel, dz)
    return z, rho_e


def _calc_dynamic_density_single(
    q: np.ndarray,
    wavelength: float,
    stack: list[Layer],
    control: Control,
    instrument: Instrument,
    poscar_dir: str | Path | None,
    form_factor_dir: str | Path | None,
    vacuum_thick: float,
    slices: int,
    max_q0: float,
    backend: str,
    workspace: DynamicWorkspace | None,
    density_tail_tol: float,
    density_internal_dq: float,
    density_auto_vacuum: bool,
) -> DynamicResult:
    z, rho_e, substrate_state, diagnostics = _build_density_components(
        wavelength,
        stack,
        poscar_dir=poscar_dir,
        form_factor_dir=form_factor_dir,
        vacuum_thick=vacuum_thick,
        slices=slices,
        max_q0=max_q0,
        workspace=workspace,
        density_tail_tol=density_tail_tol,
        density_internal_dq=density_internal_dq,
        density_auto_vacuum=density_auto_vacuum,
        q=q,
        temperature=control.temperature,
        debye_waller_table=control.debye_waller_table,
    )

    dz = substrate_state.dz
    substrate_end = substrate_state.substrate_end
    rho_rest = rho_e[substrate_end:]
    rho_0r = substrate_state.rho_0r
    rho_1r = substrate_state.rho_1r
    rho_restr = np.ascontiguousarray(rho_rest[::-1], dtype=np.complex128)
    substrate_repeats = matlab_round(stack[0].n)

    if control.pol in (0, 1):
        amplitude = propagate_amplitude_vectorized(
            q, wavelength, rho_0r, rho_1r, substrate_repeats, rho_restr, dz, control.pol, backend
        )
        refl = np.abs(amplitude) ** 2
        amplitude_s = amplitude if control.pol == 0 else None
        amplitude_p = amplitude if control.pol == 1 else None
    elif control.pol == 2:
        amplitude_s, amplitude_p = propagate_amplitudes_vectorized(
            q,
            wavelength,
            substrate_repeats,
            rho_restr,
            substrate_state,
            backend,
            workspace,
        )
        mono = np.cos(np.deg2rad(instrument.theta_m * 2.0)) ** 2
        refl = (np.abs(amplitude_s) ** 2 + mono * np.abs(amplitude_p) ** 2) / (1.0 + mono)
    else:
        raise ValueError("control.pol must be 0, 1, or 2")

    return DynamicResult(
        refl=np.real_if_close(refl).real,
        z=z,
        rho_e=rho_e,
        amplitude_s=amplitude_s,
        amplitude_p=amplitude_p,
        diagnostics=diagnostics,
    )


def calc_dynamic_density(
    q: np.ndarray,
    wavelength: float,
    stack: list[Layer],
    control: Control | None = None,
    instrument: Instrument | None = None,
    poscar_dir: str | Path | None = None,
    form_factor_dir: str | Path | None = None,
    vacuum_thick: float = 5.0,
    slices: int = 50,
    max_q0: float = 30.0,
    propagation_backend: str | None = None,
    workspace: DynamicWorkspace | None = None,
    density_tail_tol: float = 1e-10,
    density_internal_dq: float = 0.01,
    density_auto_vacuum: bool = True,
) -> DynamicResult:
    """Density-based dynamic scattering calculation ported from GenL MATLAB.

    Supports substrate-only, single-film, and multilayer stacks, including
    coherent thickness-roughness averaging for rough layers. Electron density
    uses the smooth, tail-aware analytic construction from the MATLAB v2
    routines.
    """

    if len(stack) < 1:
        raise ValueError("dynamic density calculation expects at least one layer")

    q = np.ascontiguousarray(q, dtype=np.float64)
    control = control or Control(pol=2, model="density")
    instrument = instrument or Instrument(theta_m=2.0)
    backend = (
        propagation_backend or os.environ.get("GENL_DYNAMIC_BACKEND", "reflection")
    ).lower()
    if backend not in {"auto", "reflection", "fused", "legacy"}:
        raise ValueError(
            "propagation_backend must be 'auto', 'reflection', 'fused', or 'legacy'"
        )

    realizations = _roughness_realizations(stack)
    if len(realizations) == 1:
        _w, single_stack = realizations[0]
        return _calc_dynamic_density_single(
            q,
            wavelength,
            single_stack,
            control,
            instrument,
            poscar_dir,
            form_factor_dir,
            vacuum_thick,
            slices,
            max_q0,
            backend,
            workspace,
            density_tail_tol,
            density_internal_dq,
            density_auto_vacuum,
        )

    results: list[tuple[float, DynamicResult]] = [
        (
            weight,
            _calc_dynamic_density_single(
                q,
                wavelength,
                single_stack,
                control,
                instrument,
                poscar_dir,
                form_factor_dir,
                vacuum_thick,
                slices,
                max_q0,
                backend,
                workspace,
                density_tail_tol,
                density_internal_dq,
                density_auto_vacuum,
            ),
        )
        for weight, single_stack in realizations
    ]
    longest = max(results, key=lambda item: len(item[1].z))[1]
    rho_e = np.zeros_like(longest.rho_e)
    for weight, result in results:
        rho_e[: len(result.rho_e)] += weight * result.rho_e

    amplitude_s: np.ndarray | None = None
    amplitude_p: np.ndarray | None = None
    if control.pol == 0:
        amplitude_s = sum(weight * result.amplitude_s for weight, result in results)  # type: ignore[arg-type]
        refl = np.abs(amplitude_s) ** 2
    elif control.pol == 1:
        amplitude_p = sum(weight * result.amplitude_p for weight, result in results)  # type: ignore[arg-type]
        refl = np.abs(amplitude_p) ** 2
    elif control.pol == 2:
        amplitude_s = sum(weight * result.amplitude_s for weight, result in results)  # type: ignore[arg-type]
        amplitude_p = sum(weight * result.amplitude_p for weight, result in results)  # type: ignore[arg-type]
        mono = np.cos(np.deg2rad(instrument.theta_m * 2.0)) ** 2
        refl = (np.abs(amplitude_s) ** 2 + mono * np.abs(amplitude_p) ** 2) / (1.0 + mono)
    else:
        raise ValueError("control.pol must be 0, 1, or 2")

    return DynamicResult(
        refl=np.real_if_close(refl).real,
        z=longest.z,
        rho_e=rho_e,
        amplitude_s=amplitude_s,
        amplitude_p=amplitude_p,
        diagnostics=longest.diagnostics,
    )


def propagate_vectorized(
    q: np.ndarray,
    wavelength: float,
    rho_0r: np.ndarray,
    rho_1r: np.ndarray,
    substrate_repeats: int,
    rho_restr: np.ndarray,
    dz: float,
    pol: int,
    backend: str = "reflection",
) -> np.ndarray:
    amplitude = propagate_amplitude_vectorized(
        q, wavelength, rho_0r, rho_1r, substrate_repeats, rho_restr, dz, pol, backend
    )
    return np.abs(amplitude) ** 2


def propagate_amplitudes_vectorized(
    q: np.ndarray,
    wavelength: float,
    substrate_repeats: int,
    rho_restr: np.ndarray,
    substrate_state: _SubstrateState,
    backend: str = "reflection",
    workspace: DynamicWorkspace | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    q_arr = np.ascontiguousarray(q, dtype=np.float64)
    rho_0r = np.ascontiguousarray(substrate_state.rho_0r, dtype=np.complex128)
    rho_1r = np.ascontiguousarray(substrate_state.rho_1r, dtype=np.complex128)
    rho_restr_arr = np.ascontiguousarray(rho_restr, dtype=np.complex128)
    if backend in {"auto", "reflection"} and _prepare_substrate_reflection_pair_numba is not None:
        with _NUMBA_LOCK:
            if substrate_state.reflection_pair is None:
                substrate_state.reflection_pair = _prepare_substrate_reflection_pair_numba(
                    q_arr,
                    wavelength,
                    rho_0r,
                    rho_1r,
                    max(0, substrate_repeats - 2),
                    substrate_state.dz,
                )
                if workspace is not None:
                    workspace.substrate_reflection_builds += 1
            amplitudes = _propagate_film_reflection_pair_numba(
                q_arr,
                wavelength,
                substrate_state.reflection_pair,
                rho_restr_arr,
                substrate_state.dz,
            )
        return amplitudes[0], amplitudes[1]
    if backend == "reflection":
        raise RuntimeError("reflection dynamic propagation requires numba")
    if backend in {"auto", "fused"} and _prepare_substrate_transfer_pair_numba is not None:
        with _NUMBA_LOCK:
            if substrate_state.transfer_pair is None:
                substrate_state.transfer_pair = _prepare_substrate_transfer_pair_numba(
                    q_arr,
                    wavelength,
                    rho_0r,
                    rho_1r,
                    max(0, substrate_repeats - 2),
                    substrate_state.dz,
                )
                if workspace is not None:
                    workspace.substrate_transfer_builds += 1
            amplitudes = _propagate_film_pair_numba(
                q_arr,
                wavelength,
                substrate_state.transfer_pair,
                rho_restr_arr,
                substrate_state.dz,
            )
        return amplitudes[0], amplitudes[1]
    if backend == "fused":
        raise RuntimeError("fused dynamic propagation requires numba")
    return (
        propagate_amplitude_vectorized(
            q_arr,
            wavelength,
            rho_0r,
            rho_1r,
            substrate_repeats,
            rho_restr_arr,
            substrate_state.dz,
            0,
            backend,
        ),
        propagate_amplitude_vectorized(
            q_arr,
            wavelength,
            rho_0r,
            rho_1r,
            substrate_repeats,
            rho_restr_arr,
            substrate_state.dz,
            1,
            backend,
        ),
    )


def propagate_amplitude_vectorized(
    q: np.ndarray,
    wavelength: float,
    rho_0r: np.ndarray,
    rho_1r: np.ndarray,
    substrate_repeats: int,
    rho_restr: np.ndarray,
    dz: float,
    pol: int,
    backend: str = "reflection",
) -> np.ndarray:
    q_arr = np.ascontiguousarray(q, dtype=np.float64)
    rho_0r_arr = np.ascontiguousarray(rho_0r, dtype=np.complex128)
    rho_1r_arr = np.ascontiguousarray(rho_1r, dtype=np.complex128)
    rho_restr_arr = np.ascontiguousarray(rho_restr, dtype=np.complex128)
    if backend in {"auto", "reflection"} and _prepare_substrate_reflection_pair_numba is not None:
        with _NUMBA_LOCK:
            substrate_reflection = _prepare_substrate_reflection_pair_numba(
                q_arr,
                wavelength,
                rho_0r_arr,
                rho_1r_arr,
                max(0, substrate_repeats - 2),
                dz,
            )
            return _propagate_film_reflection_pair_numba(
                q_arr, wavelength, substrate_reflection, rho_restr_arr, dz
            )[pol]
    if backend == "reflection":
        raise RuntimeError("reflection dynamic propagation requires numba")
    if backend in {"auto", "fused"} and _propagate_vectorized_fused_numba is not None:
        with _NUMBA_LOCK:
            return _propagate_vectorized_fused_numba(
                q_arr, wavelength, rho_0r_arr, rho_1r_arr, max(0, substrate_repeats - 2), rho_restr_arr, dz, pol
            )
    if backend == "fused":
        raise RuntimeError("fused dynamic propagation requires numba")

    a1, a2, a3, a4 = make_a_matrix(q_arr, wavelength, rho_1r_arr, dz, pol)
    unit_cell_matrix = do_matrix_propagation(a1, a2, a3, a4)
    exponent = max(0, substrate_repeats - 2)

    a1, a2, a3, a4 = make_a_matrix(q_arr, wavelength, rho_0r_arr, dz, pol)
    cap_matrix = do_matrix_propagation(a1, a2, a3, a4)

    a1, a2, a3, a4 = make_a_matrix(q_arr, wavelength, rho_restr_arr, dz, pol)
    film_matrix = do_matrix_propagation(a1, a2, a3, a4)

    if _combine_transfer_matrices_numba is not None:
        with _NUMBA_LOCK:
            return _combine_transfer_matrices_numba(unit_cell_matrix, cap_matrix, film_matrix, exponent)

    substrate_matrix = np.empty_like(unit_cell_matrix)
    for idx in range(len(q_arr)):
        substrate_matrix[:, :, idx] = fast_matrix_power(unit_cell_matrix[:, :, idx], exponent)
        substrate_matrix[:, :, idx] = substrate_matrix[:, :, idx] @ cap_matrix[:, :, idx]
        substrate_matrix[:, :, idx] = film_matrix[:, :, idx] @ substrate_matrix[:, :, idx]

    denom = substrate_matrix[0, 0, :]
    return np.where(denom != 0.0, substrate_matrix[1, 0, :] / np.where(denom != 0.0, denom, 1.0), 0.0 + 0.0j)


if njit is not None:
    @njit(parallel=True)
    def _combine_transfer_matrices_numba(
        unit_cell_matrix: np.ndarray,
        cap_matrix: np.ndarray,
        film_matrix: np.ndarray,
        exponent: int,
    ) -> np.ndarray:
        q_count = unit_cell_matrix.shape[2]
        amplitude = np.empty(q_count, dtype=np.complex128)
        for idx in prange(q_count):
            r00 = 1.0 + 0.0j
            r01 = 0.0 + 0.0j
            r10 = 0.0 + 0.0j
            r11 = 1.0 + 0.0j

            b00 = unit_cell_matrix[0, 0, idx]
            b01 = unit_cell_matrix[0, 1, idx]
            b10 = unit_cell_matrix[1, 0, idx]
            b11 = unit_cell_matrix[1, 1, idx]
            k = exponent
            while k > 0:
                if k % 2 == 1:
                    n00 = r00 * b00 + r01 * b10
                    n01 = r00 * b01 + r01 * b11
                    n10 = r10 * b00 + r11 * b10
                    n11 = r10 * b01 + r11 * b11
                    r00 = n00
                    r01 = n01
                    r10 = n10
                    r11 = n11

                n00 = b00 * b00 + b01 * b10
                n01 = b00 * b01 + b01 * b11
                n10 = b10 * b00 + b11 * b10
                n11 = b10 * b01 + b11 * b11
                b00 = n00
                b01 = n01
                b10 = n10
                b11 = n11

                scale = max(max(b00.real, b01.real), max(b10.real, b11.real))
                if scale != 0.0:
                    b00 = b00 / scale
                    b01 = b01 / scale
                    b10 = b10 / scale
                    b11 = b11 / scale
                k = k // 2

            c00 = cap_matrix[0, 0, idx]
            c01 = cap_matrix[0, 1, idx]
            c10 = cap_matrix[1, 0, idx]
            c11 = cap_matrix[1, 1, idx]
            n00 = r00 * c00 + r01 * c10
            n01 = r00 * c01 + r01 * c11
            n10 = r10 * c00 + r11 * c10
            n11 = r10 * c01 + r11 * c11
            r00 = n00
            r01 = n01
            r10 = n10
            r11 = n11

            f00 = film_matrix[0, 0, idx]
            f01 = film_matrix[0, 1, idx]
            f10 = film_matrix[1, 0, idx]
            f11 = film_matrix[1, 1, idx]
            n00 = f00 * r00 + f01 * r10
            n10 = f10 * r00 + f11 * r10
            amplitude[idx] = n10 / n00 if n00 != 0.0 else 0.0 + 0.0j
        return amplitude

    @njit
    def _a_values_at_layer(
        q_value: float,
        wavelength: float,
        rho_current: complex,
        rho_previous: complex,
        dz: float,
        pol: int,
    ) -> tuple[complex, complex, complex, complex]:
        k0 = 2.0 * np.pi / wavelength
        factor = 8.0 * k0**2 * wavelength**2 / (2.0 * np.pi)
        sld_current = rho_current * R0_ANGSTROM / (2.0 * np.pi)
        sld_previous = rho_previous * R0_ANGSTROM / (2.0 * np.pi)

        kz_current = np.sqrt(
            q_value**2
            - factor * sld_current.real
            + 1j * factor * sld_current.imag
        )
        kz_previous = np.sqrt(
            q_value**2
            - factor * sld_previous.real
            + 1j * factor * sld_previous.imag
        )
        exp_pos = np.exp(kz_current * (1j * dz / 2.0))

        if pol == 0:
            sum_kz = kz_previous + kz_current
            if sum_kz == 0.0 or kz_previous == 0.0:
                return 1.0 + 0.0j, 0.0 + 0.0j, 0.0 + 0.0j, 1.0 + 0.0j
            denom = 1.0 / sum_kz
            r = (kz_previous - kz_current) * denom
            t = 2.0 * kz_previous * denom
            invtp = exp_pos / t
            invtm = 1.0 / (t * exp_pos)
            return invtp, invtm * r, invtp * r, invtm

        deltan_current = wavelength**2 * sld_current.real / (2.0 * np.pi)
        betan_current = -1j * wavelength**2 * sld_current.imag / (2.0 * np.pi)
        deltan_previous = wavelength**2 * sld_previous.real / (2.0 * np.pi)
        betan_previous = -1j * wavelength**2 * sld_previous.imag / (2.0 * np.pi)
        n_current = 1.0 - deltan_current - betan_current
        n_previous = 1.0 - deltan_previous - betan_previous
        fact1 = n_previous**2 * kz_current
        fact2 = n_current**2 * kz_previous
        denom = fact1 + fact2
        if denom == 0.0 or fact1 == 0.0:
            return 1.0 + 0.0j, 0.0 + 0.0j, 0.0 + 0.0j, 1.0 + 0.0j
        r_pi = (fact1 - fact2) / denom
        t_pi = 2.0 * fact1 / denom
        invtp_pi = exp_pos / t_pi
        invtm_pi = 1.0 / (t_pi * exp_pos)
        return invtp_pi, r_pi * invtm_pi, r_pi * invtp_pi, invtm_pi

    @njit
    def _profile_matrix_at_q(
        q_value: float,
        wavelength: float,
        rho_e: np.ndarray,
        dz: float,
        pol: int,
    ) -> tuple[complex, complex, complex, complex]:
        b1 = 1.0 + 0.0j
        b2 = 0.0 + 0.0j
        b3 = 0.0 + 0.0j
        b4 = 1.0 + 0.0j

        for layer in range(len(rho_e) - 1, 0, -1):
            a1, a2, a3, a4 = _a_values_at_layer(
                q_value, wavelength, rho_e[layer], rho_e[layer - 1], dz, pol
            )
            wa1 = a3 - a1
            wa2 = a3 + a4
            wa3 = wa1 + a4
            wa4 = a2 - wa3

            t = a1 * b1
            b1_minus = b2 - b4
            u = wa1 * b1_minus
            v = wa2 * (b2 - b1)
            w = t + wa3 * (b1 - b1_minus)
            w1 = w + u
            b3_old = b3
            b3 = w1 + a4 * (b3_old - b1 + b1_minus)
            b1 = t + a2 * b3_old
            b2 = w + v + wa4 * b4
            b4 = w1 + v

        return b1, b2, b3, b4

    @njit(inline="always")
    def _winograd_step(
        a1: complex,
        a2: complex,
        a3: complex,
        a4: complex,
        b1: complex,
        b2: complex,
        b3: complex,
        b4: complex,
    ) -> tuple[complex, complex, complex, complex]:
        wa1 = a3 - a1
        wa2 = a3 + a4
        wa3 = wa1 + a4
        wa4 = a2 - wa3
        t = a1 * b1
        b1_minus = b2 - b4
        u = wa1 * b1_minus
        v = wa2 * (b2 - b1)
        w = t + wa3 * (b1 - b1_minus)
        w1 = w + u
        return (
            t + a2 * b3,
            w + v + wa4 * b4,
            w1 + a4 * (b3 - b1 + b1_minus),
            w1 + v,
        )

    @njit
    def _profile_matrix_pair_at_q(
        q_value: float,
        wavelength: float,
        rho_e: np.ndarray,
        dz: float,
    ) -> tuple[complex, complex, complex, complex, complex, complex, complex, complex]:
        sb1 = pb1 = 1.0 + 0.0j
        sb2 = pb2 = 0.0 + 0.0j
        sb3 = pb3 = 0.0 + 0.0j
        sb4 = pb4 = 1.0 + 0.0j
        k0 = 2.0 * np.pi / wavelength
        factor = 8.0 * k0**2 * wavelength**2 / (2.0 * np.pi)

        for layer in range(len(rho_e) - 1, 0, -1):
            sld_current = rho_e[layer] * R0_ANGSTROM / (2.0 * np.pi)
            sld_previous = rho_e[layer - 1] * R0_ANGSTROM / (2.0 * np.pi)
            kz_current = np.sqrt(
                q_value**2 - factor * sld_current.real + 1j * factor * sld_current.imag
            )
            kz_previous = np.sqrt(
                q_value**2 - factor * sld_previous.real + 1j * factor * sld_previous.imag
            )
            exp_pos = np.exp(kz_current * (1j * dz / 2.0))

            sum_kz = kz_previous + kz_current
            if sum_kz != 0.0 and kz_previous != 0.0:
                denom = 1.0 / sum_kz
                reflection = (kz_previous - kz_current) * denom
                transmission = 2.0 * kz_previous * denom
                invtp = exp_pos / transmission
                invtm = 1.0 / (transmission * exp_pos)
                sb1, sb2, sb3, sb4 = _winograd_step(
                    invtp,
                    invtm * reflection,
                    invtp * reflection,
                    invtm,
                    sb1,
                    sb2,
                    sb3,
                    sb4,
                )

            deltan_current = wavelength**2 * sld_current.real / (2.0 * np.pi)
            betan_current = -1j * wavelength**2 * sld_current.imag / (2.0 * np.pi)
            deltan_previous = wavelength**2 * sld_previous.real / (2.0 * np.pi)
            betan_previous = -1j * wavelength**2 * sld_previous.imag / (2.0 * np.pi)
            n_current = 1.0 - deltan_current - betan_current
            n_previous = 1.0 - deltan_previous - betan_previous
            fact1 = n_previous**2 * kz_current
            fact2 = n_current**2 * kz_previous
            denom_pi = fact1 + fact2
            if denom_pi != 0.0 and fact1 != 0.0:
                reflection_pi = (fact1 - fact2) / denom_pi
                transmission_pi = 2.0 * fact1 / denom_pi
                invtp_pi = exp_pos / transmission_pi
                invtm_pi = 1.0 / (transmission_pi * exp_pos)
                pb1, pb2, pb3, pb4 = _winograd_step(
                    invtp_pi,
                    reflection_pi * invtm_pi,
                    reflection_pi * invtp_pi,
                    invtm_pi,
                    pb1,
                    pb2,
                    pb3,
                    pb4,
                )

        return sb1, sb2, sb3, sb4, pb1, pb2, pb3, pb4

    @njit(inline="always")
    def _matrix_power_scaled(
        b00: complex,
        b01: complex,
        b10: complex,
        b11: complex,
        exponent: int,
    ) -> tuple[complex, complex, complex, complex]:
        r00 = 1.0 + 0.0j
        r01 = 0.0 + 0.0j
        r10 = 0.0 + 0.0j
        r11 = 1.0 + 0.0j
        k = exponent
        while k > 0:
            if k % 2 == 1:
                r00, r01, r10, r11 = (
                    r00 * b00 + r01 * b10,
                    r00 * b01 + r01 * b11,
                    r10 * b00 + r11 * b10,
                    r10 * b01 + r11 * b11,
                )
            b00, b01, b10, b11 = (
                b00 * b00 + b01 * b10,
                b00 * b01 + b01 * b11,
                b10 * b00 + b11 * b10,
                b10 * b01 + b11 * b11,
            )
            scale = max(max(b00.real, b01.real), max(b10.real, b11.real))
            if scale != 0.0:
                b00 /= scale
                b01 /= scale
                b10 /= scale
                b11 /= scale
            k //= 2
        return r00, r01, r10, r11

    @njit(inline="always")
    def _apply_profile_reflection_pair_at_q(
        q_value: float,
        wavelength: float,
        rho_e: np.ndarray,
        dz: float,
        reflection_s: complex,
        reflection_p: complex,
    ) -> tuple[complex, complex]:
        if len(rho_e) < 2:
            return reflection_s, reflection_p

        factor = 8.0 * (2.0 * np.pi / wavelength) ** 2 * wavelength**2 / (2.0 * np.pi)
        sld_current = rho_e[-1] * R0_ANGSTROM / (2.0 * np.pi)
        kz_current = np.sqrt(
            q_value**2 - factor * sld_current.real + 1j * factor * sld_current.imag
        )
        n_current = (
            1.0
            - wavelength**2 * sld_current.real / (2.0 * np.pi)
            + 1j * wavelength**2 * sld_current.imag / (2.0 * np.pi)
        )

        for layer in range(len(rho_e) - 1, 0, -1):
            sld_previous = rho_e[layer - 1] * R0_ANGSTROM / (2.0 * np.pi)
            kz_previous = np.sqrt(
                q_value**2
                - factor * sld_previous.real
                + 1j * factor * sld_previous.imag
            )
            n_previous = (
                1.0
                - wavelength**2 * sld_previous.real / (2.0 * np.pi)
                + 1j * wavelength**2 * sld_previous.imag / (2.0 * np.pi)
            )
            phase = np.exp(-1j * kz_current * dz)

            sum_kz = kz_previous + kz_current
            interface_s = (kz_previous - kz_current) / sum_kz if sum_kz != 0.0 else 0.0 + 0.0j
            x = phase * reflection_s
            denom_s = 1.0 + interface_s * x
            reflection_s = (interface_s + x) / denom_s if denom_s != 0.0 else 0.0 + 0.0j

            fact1 = n_previous**2 * kz_current
            fact2 = n_current**2 * kz_previous
            denom_p = fact1 + fact2
            interface_p = (fact1 - fact2) / denom_p if denom_p != 0.0 else 0.0 + 0.0j
            x = phase * reflection_p
            denom_rp = 1.0 + interface_p * x
            reflection_p = (interface_p + x) / denom_rp if denom_rp != 0.0 else 0.0 + 0.0j

            sld_current = sld_previous
            kz_current = kz_previous
            n_current = n_previous

        return reflection_s, reflection_p

    @njit
    def _profile_mobius_at_q(
        q_value: float,
        wavelength: float,
        rho_e: np.ndarray,
        dz: float,
        pol: int,
    ) -> tuple[complex, complex, complex, complex]:
        h11 = 1.0 + 0.0j
        h12 = 0.0 + 0.0j
        h21 = 0.0 + 0.0j
        h22 = 1.0 + 0.0j
        if len(rho_e) < 2:
            return h11, h12, h21, h22

        factor = 8.0 * (2.0 * np.pi / wavelength) ** 2 * wavelength**2 / (2.0 * np.pi)
        sld_current = rho_e[-1] * R0_ANGSTROM / (2.0 * np.pi)
        kz_current = np.sqrt(
            q_value**2 - factor * sld_current.real + 1j * factor * sld_current.imag
        )
        n_current = (
            1.0
            - wavelength**2 * sld_current.real / (2.0 * np.pi)
            + 1j * wavelength**2 * sld_current.imag / (2.0 * np.pi)
        )

        for layer in range(len(rho_e) - 1, 0, -1):
            sld_previous = rho_e[layer - 1] * R0_ANGSTROM / (2.0 * np.pi)
            kz_previous = np.sqrt(
                q_value**2
                - factor * sld_previous.real
                + 1j * factor * sld_previous.imag
            )
            n_previous = (
                1.0
                - wavelength**2 * sld_previous.real / (2.0 * np.pi)
                + 1j * wavelength**2 * sld_previous.imag / (2.0 * np.pi)
            )
            if pol == 0:
                sum_kz = kz_previous + kz_current
                interface = (kz_previous - kz_current) / sum_kz if sum_kz != 0.0 else 0.0 + 0.0j
            else:
                fact1 = n_previous**2 * kz_current
                fact2 = n_current**2 * kz_previous
                denom_p = fact1 + fact2
                interface = (fact1 - fact2) / denom_p if denom_p != 0.0 else 0.0 + 0.0j
            phase = np.exp(-1j * kz_current * dz)
            interface_phase = interface * phase
            h11, h12, h21, h22 = (
                phase * h11 + interface * h21,
                phase * h12 + interface * h22,
                interface_phase * h11 + h21,
                interface_phase * h12 + h22,
            )
            scale = max(max(abs(h11), abs(h12)), max(abs(h21), abs(h22)))
            if scale != 0.0:
                h11 /= scale
                h12 /= scale
                h21 /= scale
                h22 /= scale
            sld_current = sld_previous
            kz_current = kz_previous
            n_current = n_previous

        return h11, h12, h21, h22

    @njit
    def _profile_mobius_pair_at_q(
        q_value: float,
        wavelength: float,
        rho_e: np.ndarray,
        dz: float,
    ) -> tuple[complex, complex, complex, complex, complex, complex, complex, complex]:
        sh11 = ph11 = 1.0 + 0.0j
        sh12 = ph12 = 0.0 + 0.0j
        sh21 = ph21 = 0.0 + 0.0j
        sh22 = ph22 = 1.0 + 0.0j
        if len(rho_e) < 2:
            return sh11, sh12, sh21, sh22, ph11, ph12, ph21, ph22

        factor = 8.0 * (2.0 * np.pi / wavelength) ** 2 * wavelength**2 / (2.0 * np.pi)
        sld_current = rho_e[-1] * R0_ANGSTROM / (2.0 * np.pi)
        kz_current = np.sqrt(
            q_value**2 - factor * sld_current.real + 1j * factor * sld_current.imag
        )
        n_current = (
            1.0
            - wavelength**2 * sld_current.real / (2.0 * np.pi)
            + 1j * wavelength**2 * sld_current.imag / (2.0 * np.pi)
        )

        for layer in range(len(rho_e) - 1, 0, -1):
            sld_previous = rho_e[layer - 1] * R0_ANGSTROM / (2.0 * np.pi)
            kz_previous = np.sqrt(
                q_value**2 - factor * sld_previous.real + 1j * factor * sld_previous.imag
            )
            n_previous = (
                1.0
                - wavelength**2 * sld_previous.real / (2.0 * np.pi)
                + 1j * wavelength**2 * sld_previous.imag / (2.0 * np.pi)
            )
            phase = np.exp(-1j * kz_current * dz)
            sum_kz = kz_previous + kz_current
            interface_s = (kz_previous - kz_current) / sum_kz if sum_kz != 0.0 else 0.0 + 0.0j
            fact1 = n_previous**2 * kz_current
            fact2 = n_current**2 * kz_previous
            denom_p = fact1 + fact2
            interface_p = (fact1 - fact2) / denom_p if denom_p != 0.0 else 0.0 + 0.0j

            interface_phase = interface_s * phase
            sh11, sh12, sh21, sh22 = (
                phase * sh11 + interface_s * sh21,
                phase * sh12 + interface_s * sh22,
                interface_phase * sh11 + sh21,
                interface_phase * sh12 + sh22,
            )
            scale = max(max(abs(sh11), abs(sh12)), max(abs(sh21), abs(sh22)))
            if scale != 0.0:
                sh11 /= scale
                sh12 /= scale
                sh21 /= scale
                sh22 /= scale

            interface_phase = interface_p * phase
            ph11, ph12, ph21, ph22 = (
                phase * ph11 + interface_p * ph21,
                phase * ph12 + interface_p * ph22,
                interface_phase * ph11 + ph21,
                interface_phase * ph12 + ph22,
            )
            scale = max(max(abs(ph11), abs(ph12)), max(abs(ph21), abs(ph22)))
            if scale != 0.0:
                ph11 /= scale
                ph12 /= scale
                ph21 /= scale
                ph22 /= scale

            sld_current = sld_previous
            kz_current = kz_previous
            n_current = n_previous

        return sh11, sh12, sh21, sh22, ph11, ph12, ph21, ph22

    @njit(inline="always")
    def _mobius_power_abs_scaled(
        b00: complex,
        b01: complex,
        b10: complex,
        b11: complex,
        exponent: int,
    ) -> tuple[complex, complex, complex, complex]:
        r00 = 1.0 + 0.0j
        r01 = 0.0 + 0.0j
        r10 = 0.0 + 0.0j
        r11 = 1.0 + 0.0j
        k = exponent
        while k > 0:
            if k % 2 == 1:
                r00, r01, r10, r11 = (
                    r00 * b00 + r01 * b10,
                    r00 * b01 + r01 * b11,
                    r10 * b00 + r11 * b10,
                    r10 * b01 + r11 * b11,
                )
                scale = max(max(abs(r00), abs(r01)), max(abs(r10), abs(r11)))
                if scale != 0.0:
                    r00 /= scale
                    r01 /= scale
                    r10 /= scale
                    r11 /= scale
            k //= 2
            if k > 0:
                b00, b01, b10, b11 = (
                    b00 * b00 + b01 * b10,
                    b00 * b01 + b01 * b11,
                    b10 * b00 + b11 * b10,
                    b10 * b01 + b11 * b11,
                )
                scale = max(max(abs(b00), abs(b01)), max(abs(b10), abs(b11)))
                if scale != 0.0:
                    b00 /= scale
                    b01 /= scale
                    b10 /= scale
                    b11 /= scale
        return r00, r01, r10, r11

    @njit(parallel=True)
    def _prepare_substrate_reflection_pair_numba(
        q: np.ndarray,
        wavelength: float,
        rho_0r: np.ndarray,
        rho_1r: np.ndarray,
        exponent: int,
        dz: float,
    ) -> np.ndarray:
        reflection = np.empty((2, len(q)), dtype=np.complex128)
        for idx in prange(len(q)):
            cap_s, cap_p = _apply_profile_reflection_pair_at_q(
                q[idx], wavelength, rho_0r, dz, 0.0 + 0.0j, 0.0 + 0.0j
            )
            maps = _profile_mobius_pair_at_q(q[idx], wavelength, rho_1r, dz)
            for pol in range(2):
                offset = pol * 4
                h00 = maps[offset]
                h01 = maps[offset + 1]
                h10 = maps[offset + 2]
                h11 = maps[offset + 3]
                p00, p01, p10, p11 = _mobius_power_abs_scaled(
                    h00, h01, h10, h11, exponent
                )
                cap = cap_s if pol == 0 else cap_p
                denom = p10 * cap + p11
                reflection[pol, idx] = (p00 * cap + p01) / denom if denom != 0.0 else 0.0 + 0.0j
        return reflection

    @njit(parallel=True)
    def _propagate_film_reflection_pair_numba(
        q: np.ndarray,
        wavelength: float,
        substrate_reflection: np.ndarray,
        rho_restr: np.ndarray,
        dz: float,
    ) -> np.ndarray:
        amplitudes = np.empty((2, len(q)), dtype=np.complex128)
        for idx in prange(len(q)):
            amplitudes[0, idx], amplitudes[1, idx] = _apply_profile_reflection_pair_at_q(
                q[idx],
                wavelength,
                rho_restr,
                dz,
                substrate_reflection[0, idx],
                substrate_reflection[1, idx],
            )
        return amplitudes

    @njit(parallel=True)
    def _prepare_substrate_transfer_pair_numba(
        q: np.ndarray,
        wavelength: float,
        rho_0r: np.ndarray,
        rho_1r: np.ndarray,
        exponent: int,
        dz: float,
    ) -> np.ndarray:
        transfer = np.empty((2, 4, len(q)), dtype=np.complex128)
        for idx in prange(len(q)):
            matrices = _profile_matrix_pair_at_q(q[idx], wavelength, rho_1r, dz)
            caps = _profile_matrix_pair_at_q(q[idx], wavelength, rho_0r, dz)
            for pol in range(2):
                offset = pol * 4
                r00, r01, r10, r11 = _matrix_power_scaled(
                    matrices[offset],
                    matrices[offset + 1],
                    matrices[offset + 2],
                    matrices[offset + 3],
                    exponent,
                )
                c00 = caps[offset]
                c01 = caps[offset + 1]
                c10 = caps[offset + 2]
                c11 = caps[offset + 3]
                transfer[pol, 0, idx] = r00 * c00 + r01 * c10
                transfer[pol, 1, idx] = r00 * c01 + r01 * c11
                transfer[pol, 2, idx] = r10 * c00 + r11 * c10
                transfer[pol, 3, idx] = r10 * c01 + r11 * c11
        return transfer

    @njit(parallel=True)
    def _propagate_film_pair_numba(
        q: np.ndarray,
        wavelength: float,
        substrate_transfer: np.ndarray,
        rho_restr: np.ndarray,
        dz: float,
    ) -> np.ndarray:
        amplitudes = np.empty((2, len(q)), dtype=np.complex128)
        for idx in prange(len(q)):
            films = _profile_matrix_pair_at_q(q[idx], wavelength, rho_restr, dz)
            for pol in range(2):
                offset = pol * 4
                f00 = films[offset]
                f01 = films[offset + 1]
                f10 = films[offset + 2]
                f11 = films[offset + 3]
                s00 = substrate_transfer[pol, 0, idx]
                s10 = substrate_transfer[pol, 2, idx]
                n00 = f00 * s00 + f01 * s10
                n10 = f10 * s00 + f11 * s10
                amplitudes[pol, idx] = n10 / n00 if n00 != 0.0 else 0.0 + 0.0j
        return amplitudes

    @njit(parallel=True)
    def _propagate_vectorized_fused_numba(
        q: np.ndarray,
        wavelength: float,
        rho_0r: np.ndarray,
        rho_1r: np.ndarray,
        exponent: int,
        rho_restr: np.ndarray,
        dz: float,
        pol: int,
    ) -> np.ndarray:
        amplitude = np.empty(len(q), dtype=np.complex128)
        for idx in prange(len(q)):
            q_value = q[idx]
            r00 = 1.0 + 0.0j
            r01 = 0.0 + 0.0j
            r10 = 0.0 + 0.0j
            r11 = 1.0 + 0.0j

            b00, b01, b10, b11 = _profile_matrix_at_q(q_value, wavelength, rho_1r, dz, pol)
            k = exponent
            while k > 0:
                if k % 2 == 1:
                    n00 = r00 * b00 + r01 * b10
                    n01 = r00 * b01 + r01 * b11
                    n10 = r10 * b00 + r11 * b10
                    n11 = r10 * b01 + r11 * b11
                    r00 = n00
                    r01 = n01
                    r10 = n10
                    r11 = n11

                n00 = b00 * b00 + b01 * b10
                n01 = b00 * b01 + b01 * b11
                n10 = b10 * b00 + b11 * b10
                n11 = b10 * b01 + b11 * b11
                b00 = n00
                b01 = n01
                b10 = n10
                b11 = n11

                scale = max(max(b00.real, b01.real), max(b10.real, b11.real))
                if scale != 0.0:
                    b00 = b00 / scale
                    b01 = b01 / scale
                    b10 = b10 / scale
                    b11 = b11 / scale
                k = k // 2

            c00, c01, c10, c11 = _profile_matrix_at_q(q_value, wavelength, rho_0r, dz, pol)
            n00 = r00 * c00 + r01 * c10
            n01 = r00 * c01 + r01 * c11
            n10 = r10 * c00 + r11 * c10
            n11 = r10 * c01 + r11 * c11
            r00 = n00
            r01 = n01
            r10 = n10
            r11 = n11

            f00, f01, f10, f11 = _profile_matrix_at_q(q_value, wavelength, rho_restr, dz, pol)
            n00 = f00 * r00 + f01 * r10
            n10 = f10 * r00 + f11 * r10
            amplitude[idx] = n10 / n00 if n00 != 0.0 else 0.0 + 0.0j
        return amplitude

else:
    _combine_transfer_matrices_numba = None
    _prepare_substrate_reflection_pair_numba = None
    _propagate_film_reflection_pair_numba = None
    _prepare_substrate_transfer_pair_numba = None
    _propagate_film_pair_numba = None
    _propagate_vectorized_fused_numba = None


def make_a_matrix(
    q: np.ndarray,
    wavelength: float,
    rho_e: np.ndarray,
    dz: float,
    pol: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    k0 = 2.0 * np.pi / wavelength
    factor = 8.0 * k0**2 * wavelength**2 / (2.0 * np.pi)
    sld = rho_e * R0_ANGSTROM / (2.0 * np.pi)
    delta = factor * np.real(sld)
    beta = 1j * factor * np.imag(sld)

    kz_all = np.sqrt(q[np.newaxis, :] ** 2 - delta[:, np.newaxis] + beta[:, np.newaxis])
    kz_shifted = np.roll(kz_all, 1, axis=0)
    exp_pos = np.exp(kz_all * (1j * dz / 2.0))

    if pol == 0:
        sum_kz = kz_shifted + kz_all
        valid = (sum_kz != 0.0) & (kz_shifted != 0.0)
        safe_sum = np.where(valid, sum_kz, 1.0)
        denom = 1.0 / safe_sum
        r = np.where(valid, (kz_shifted - kz_all) * denom, 0.0 + 0.0j)
        t = np.where(valid, 2.0 * kz_shifted * denom, 1.0 + 0.0j)
        invtp = np.where(valid, exp_pos / t, 1.0 + 0.0j)
        invtm = np.where(valid, 1.0 / (t * exp_pos), 1.0 + 0.0j)
        return invtp, invtm * r, invtp * r, invtm

    if pol == 1:
        deltan = wavelength**2 * np.real(sld) / (2.0 * np.pi)
        betan = -1j * wavelength**2 * np.imag(sld) / (2.0 * np.pi)
        n = 1.0 - deltan[:, np.newaxis] - betan[:, np.newaxis]
        n_shifted = np.roll(n, 1, axis=0)
        fact1 = n_shifted**2 * kz_all
        fact2 = n**2 * kz_shifted
        denom = fact1 + fact2
        valid = (denom != 0.0) & (fact1 != 0.0)
        safe_denom = np.where(valid, denom, 1.0)
        r_pi = np.where(valid, (fact1 - fact2) / safe_denom, 0.0 + 0.0j)
        t_pi = np.where(valid, 2.0 * fact1 / safe_denom, 1.0 + 0.0j)
        invtp_pi = np.where(valid, exp_pos / t_pi, 1.0 + 0.0j)
        invtm_pi = np.where(valid, 1.0 / (t_pi * exp_pos), 1.0 + 0.0j)
        return invtp_pi, r_pi * invtm_pi, r_pi * invtp_pi, invtm_pi

    raise ValueError("pol must be 0 or 1")


def do_matrix_propagation(
    a1: np.ndarray,
    a2: np.ndarray,
    a3: np.ndarray,
    a4: np.ndarray,
) -> np.ndarray:
    layers, q_count = a1.shape
    b1 = np.ones(q_count, dtype=complex)
    b2 = np.zeros(q_count, dtype=complex)
    b3 = np.zeros(q_count, dtype=complex)
    b4 = np.ones(q_count, dtype=complex)

    wa1 = a3 - a1
    wa2 = a3 + a4
    wa3 = wa1 + a4
    wa4 = a2 - wa3

    for layer in range(layers - 1, 0, -1):
        t = a1[layer, :] * b1
        b1_minus = b2 - b4
        u = wa1[layer, :] * b1_minus
        v = wa2[layer, :] * (b2 - b1)
        w = t + wa3[layer, :] * (b1 - b1_minus)
        w1 = w + u
        b3_old = b3
        b3 = w1 + a4[layer, :] * (b3_old - b1 + b1_minus)
        b1 = t + a2[layer, :] * b3_old
        b2 = w + v + wa4[layer, :] * b4
        b4 = w1 + v

    result = np.zeros((2, 2, q_count), dtype=complex)
    result[0, 0, :] = b1
    result[0, 1, :] = b2
    result[1, 0, :] = b3
    result[1, 1, :] = b4
    return result


def fast_matrix_power(matrix: np.ndarray, exponent: int) -> np.ndarray:
    if exponent == 0:
        return np.eye(2, dtype=complex)
    result = np.eye(2, dtype=complex)
    base = matrix.copy()
    k = int(exponent)
    while k > 0:
        if k % 2 == 1:
            result = result @ base
        base = base @ base
        scale = np.max(np.real(base))
        if scale != 0:
            base = base / scale
        k //= 2
    return result


def _smooth_flat_window(q: np.ndarray, qpass: float, qstop: float) -> np.ndarray:
    window = np.ones_like(q)
    window[q >= qstop] = 0.0
    transition = (q > qpass) & (q < qstop)
    if np.any(transition):
        t = (q[transition] - qpass) / (qstop - qpass)
        left = np.exp(-1.0 / t)
        right = np.exp(-1.0 / (1.0 - t))
        window[transition] = 1.0 - left / (left + right)
    return window


def _density_primitive_sum_blocks(
    q: np.ndarray, base: np.ndarray, x: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    rho = np.zeros_like(x, dtype=complex)
    primitive = np.zeros_like(x, dtype=complex)
    q_column = q[:, np.newaxis]
    base_row = base[np.newaxis, :]
    base_over_q = base[1:] / q[1:]
    for first in range(0, len(x), 128):
        block = slice(first, min(first + 128, len(x)))
        phase = q_column * x[block][np.newaxis, :]
        rho[block] = base_row @ np.cos(phase)
        primitive[block] = base[0] * x[block] + base_over_q @ np.sin(phase[1:])
    return rho, primitive


def _build_atomic_density_kernel(
    a: np.ndarray,
    b: np.ndarray,
    c: float,
    f_1: float,
    f_2: float,
    debye_waller: float,
    qpass: float,
    qstop: float,
    tail_tol: float,
    internal_dq: float,
) -> _AtomicDensityKernel:
    intervals = int(np.ceil(qstop / internal_dq))
    intervals += intervals % 2
    q = np.linspace(0.0, qstop, intervals + 1)
    h = qstop / intervals
    weights = np.ones_like(q)
    weights[1:-1:2] = 4.0
    weights[2:-1:2] = 2.0
    weights *= h / 3.0

    u = (q / (4.0 * np.pi)) ** 2
    form_factor = (c + f_1 - 1j * f_2) * np.exp(-debye_waller * u)
    form_factor += np.sum(
        a[:, np.newaxis] * np.exp(-(b + debye_waller)[:, np.newaxis] * u),
        axis=0,
    )
    base = 2.0 * weights * form_factor * _smooth_flat_window(q, qpass, qstop)

    dx = np.pi / (16.0 * qstop)
    radius = 8.0
    for _ in range(8):
        x = np.arange(0.0, radius + dx * 0.5, dx)
        rho, primitive = _density_primitive_sum_blocks(q, base, x)
        scale = float(np.max(np.abs(rho)))
        if scale == 0.0:
            return _AtomicDensityKernel(dx=dx, primitive=np.zeros(2, dtype=complex), support=0.0)
        envelope = np.maximum.accumulate(np.abs(rho)[::-1])[::-1]
        indices = np.flatnonzero(envelope <= tail_tol * scale)
        if indices.size:
            return _AtomicDensityKernel(
                dx=dx,
                primitive=primitive,
                support=float(x[indices[0]]),
            )
        radius *= 2.0
    return _AtomicDensityKernel(dx=dx, primitive=primitive, support=radius / 2.0)


def _primitive_interp(kernel: _AtomicDensityKernel, x: np.ndarray) -> np.ndarray:
    absolute = np.abs(x)
    values = kernel.primitive
    if len(values) < 2 or kernel.dx <= 0.0:
        return np.sign(x) * values[-1]
    upper = len(values) - 1
    position = absolute / kernel.dx
    lower = np.minimum(position.astype(np.int64), upper - 1)
    fraction = position - lower
    interpolated = values[lower] + fraction * (values[lower + 1] - values[lower])
    interpolated[absolute >= upper * kernel.dx] = values[-1]
    return np.sign(x) * interpolated


def _add_atom_density_analytic(
    rho_e: np.ndarray,
    z: np.ndarray,
    pos_z: float,
    area: float,
    kernel: _AtomicDensityKernel,
    dz: float,
) -> None:
    if kernel.support <= 0.0 or z.size == 0:
        return
    padding = 1e-9 * max(dz, 1.0)
    lower = pos_z - kernel.support - dz / 2.0 - padding
    upper = pos_z + kernel.support + dz / 2.0 + padding
    first = max(0, int(np.ceil((lower - z[0]) / dz)))
    last = min(len(z) - 1, int(np.floor((upper - z[0]) / dz)))
    if last < first:
        return
    indices = np.arange(first, last + 1)
    centers = z[indices] - pos_z
    contribution = (
        _primitive_interp(kernel, centers + dz / 2.0)
        - _primitive_interp(kernel, centers - dz / 2.0)
    ) / dz
    rho_e[indices] += contribution / area


def _structure_file_stamp(path: Path) -> tuple[int, int] | None:
    try:
        stat = path.stat()
        return (int(stat.st_mtime_ns), int(stat.st_size))
    except OSError:
        return None


def _prepare_layer(
    layer: Layer,
    wavelength: float,
    poscar_dir: str | Path | None,
    form_factor_dir: str | Path | None,
    workspace: DynamicWorkspace | None = None,
    *,
    density_qpass: float = 0.0,
    density_qstop: float = 30.0,
    density_tail_tol: float = 1e-10,
    density_internal_dq: float = 0.01,
    temperature: float = 293.0,
    debye_waller_table: str = "full",
) -> dict[str, np.ndarray | float | PoscarStructure]:
    poscar_path = Path(layer.filename)
    if poscar_dir is not None and not poscar_path.is_absolute():
        poscar_path = Path(poscar_dir) / poscar_path
    poscar_path = poscar_path.resolve()
    form_factor_path = None if form_factor_dir is None else str(Path(form_factor_dir).resolve())
    override_key = debye_override_key(getattr(layer, "debye_waller", None))
    material_key = (
        str(poscar_path),
        _structure_file_stamp(poscar_path),
        float(wavelength),
        float(density_qpass),
        float(density_qstop),
        float(density_tail_tol),
        float(density_internal_dq),
        float(temperature),
        str(debye_waller_table),
        override_key,
        form_factor_path,
    )
    material = None if workspace is None else workspace.materials.get(material_key)
    if material is None:
        structure = read_poscar(poscar_path)
        kernels: list[_AtomicDensityKernel] = []
        for element, count in zip(structure.types, structure.type_counts):
            atomic_number = ELEMENT_SYMBOLS.index(element) + 1
            b_factor = resolve_layer_debye_waller(
                layer,
                element,
                atomic_number,
                temperature=temperature,
                debye_waller_table=debye_waller_table,
            )
            kernel_key = (
                atomic_number,
                float(wavelength),
                float(density_qpass),
                float(density_qstop),
                float(density_tail_tol),
                float(density_internal_dq),
                round(float(b_factor), 12),
                form_factor_path,
            )
            kernel = (
                None
                if workspace is None
                else workspace.atomic_kernels.get(kernel_key)
            )
            if kernel is None:
                coefficients = read_form_factor_coefficients(
                    atomic_number, wavelength, form_factor_dir
                )
                kernel = _build_atomic_density_kernel(
                    coefficients.a[0],
                    coefficients.b[0],
                    float(coefficients.c[0]),
                    float(coefficients.f_1[0]),
                    float(coefficients.f_2[0]),
                    float(b_factor),
                    density_qpass,
                    density_qstop,
                    density_tail_tol,
                    density_internal_dq,
                )
                if workspace is not None:
                    workspace.atomic_kernels[kernel_key] = kernel
            kernels.extend([kernel] * int(count))
        material = _PreparedMaterial(structure=structure, kernels=tuple(kernels))
        if workspace is not None:
            workspace.materials[material_key] = material
            workspace.material_builds += 1
    structure = material.structure
    scaling, area, _ = _layer_geometry(structure, layer)
    z_s = structure.positions @ scaling

    return {
        "structure": structure,
        "scaling": scaling,
        "area": area,
        "lat_par": float(np.linalg.norm(scaling)),
        "z_s": z_s,
        "kernels": material.kernels,
    }


def _substrate_cache_key(
    q: np.ndarray,
    wavelength: float,
    layer: Layer,
    poscar_dir: str | Path | None,
    form_factor_dir: str | Path | None,
    vacuum_thick: float,
    slices: int,
    max_q0: float,
    density_tail_tol: float,
    density_internal_dq: float,
    *,
    temperature: float = 293.0,
    debye_waller_table: str = "full",
) -> tuple[object, ...]:
    sub_path = Path(layer.filename)
    if poscar_dir is not None and not sub_path.is_absolute():
        sub_path = Path(poscar_dir) / sub_path
    return (
        q.shape,
        q.tobytes(),
        float(wavelength),
        str(layer.filename),
        _structure_file_stamp(sub_path.resolve()),
        int(layer.direction),
        float(layer.n),
        float(layer.scale),
        float(layer.area_scale),
        debye_override_key(getattr(layer, "debye_waller", None)),
        float(temperature),
        str(debye_waller_table),
        None if poscar_dir is None else str(Path(poscar_dir).resolve()),
        None if form_factor_dir is None else str(Path(form_factor_dir).resolve()),
        float(vacuum_thick),
        int(slices),
        float(max_q0),
        float(density_tail_tol),
        float(density_internal_dq),
    )


def _substrate_density_piece_analytic(
    z: np.ndarray,
    dz: float,
    lat_par: float,
    area: float,
    atom_positions: np.ndarray,
    kernels: tuple[_AtomicDensityKernel, ...],
    mode: str,
    reference_cell: int,
) -> np.ndarray:
    rho = np.zeros_like(z, dtype=complex)
    z_min = float(np.min(z) - dz / 2.0)
    z_max = float(np.max(z) + dz / 2.0)
    for atom_position, kernel in zip(atom_positions, kernels):
        first_cell = int(np.ceil((z_min - kernel.support - atom_position) / lat_par))
        last_cell = int(np.floor((z_max + kernel.support - atom_position) / lat_par))
        if mode == "bottom":
            first_cell = max(first_cell, 0)
        elif mode == "top":
            last_cell = min(last_cell, reference_cell)
        elif mode != "periodic":
            raise ValueError(f"Unknown substrate density mode: {mode}")
        for cell in range(first_cell, last_cell + 1):
            _add_atom_density_analytic(
                rho,
                z,
                float(atom_position + cell * lat_par),
                area,
                kernel,
                dz,
            )
    return rho


def _build_substrate_state(
    substrate: dict[str, object],
    vacuum_thick: float,
    slices: int,
) -> _SubstrateState:
    lat_par = float(substrate["lat_par"])
    area = float(substrate["area"])
    atom_positions = np.asarray(substrate["z_s"], dtype=float)
    kernels = substrate["kernels"]
    dz = lat_par / slices
    vacuum_slices = matlab_round(vacuum_thick / dz)
    vacuum_thick_exact = dz * vacuum_slices
    max_support = max((kernel.support for kernel in kernels), default=0.0)
    support_end = float(np.max(atom_positions) + 3.0 * lat_par + max_support)
    z = np.arange(-vacuum_thick_exact, support_end + dz * 0.5, dz)

    substrate_end = vacuum_slices + slices * 2 - 1
    cell_boundary = vacuum_slices + slices - 1
    z_0 = z[: cell_boundary + 1]
    z_1 = z[cell_boundary : substrate_end + 1]
    z_rest = z[substrate_end:]
    rho_0 = _substrate_density_piece_analytic(
        z_0, dz, lat_par, area, atom_positions, kernels, "bottom", 0
    )
    rho_1 = _substrate_density_piece_analytic(
        z_1, dz, lat_par, area, atom_positions, kernels, "periodic", 1
    )
    rho_rest = _substrate_density_piece_analytic(
        z_rest, dz, lat_par, area, atom_positions, kernels, "top", 2
    )

    rho_prefix = np.zeros_like(z, dtype=complex)
    rho_prefix[: cell_boundary + 1] = rho_0
    rho_prefix[cell_boundary : substrate_end + 1] = rho_1
    rho_prefix[substrate_end:] = rho_rest
    return _SubstrateState(
        dz=dz,
        vacuum_slices=vacuum_slices,
        substrate_end=substrate_end,
        rho_prefix=rho_prefix,
        rho_0r=rho_0[::-1].copy(),
        rho_1r=rho_1[::-1].copy(),
    )


def _layer_geometry(structure: PoscarStructure, layer: Layer) -> tuple[np.ndarray, float, float]:
    area_scale = float(np.sqrt(layer.area_scale))
    axes = [structure.a1, structure.a2, structure.a3]
    direction_index = layer.direction - 1
    scaling = axes[direction_index] * layer.scale
    transverse = [axis * area_scale for idx, axis in enumerate(axes) if idx != direction_index]
    area = float(abs(np.linalg.norm(np.cross(transverse[0], transverse[1]))))
    unit_cell_volume = float(abs(np.dot(scaling, np.cross(transverse[0], transverse[1]))))
    return scaling, area, unit_cell_volume
