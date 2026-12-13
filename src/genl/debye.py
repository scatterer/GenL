from __future__ import annotations

import numpy as np

from .form_factors import ELEMENT_SYMBOLS

# 6 * h^2 / (u * k_B) * 1e20 [Angstrom^2 * u * K] using SI 2019 exact constants.
_DEBYE_PREFACTOR_CONST = 11492.775914266586
_REF_TEMPERATURE_K = 293.0
_GAUSS_NODES_32, _GAUSS_WEIGHTS_32 = np.polynomial.legendre.leggauss(32)

# Legacy 20-element Sears room-temperature B factors (A^2) from MATLAB DB_prefactor.
_MATLAB_DEBYE_WALLER_B: dict[int, float] = {
    3: 4.1,
    11: 7.9,
    13: 0.86,
    14: 0.45,
    19: 12.0,
    23: 0.55,
    24: 0.26,
    26: 0.35,
    28: 0.37,
    29: 0.57,
    32: 0.57,
    41: 0.49,
    42: 0.25,
    46: 0.45,
    47: 0.79,
    73: 0.32,
    74: 0.18,
    78: 0.32,
    79: 0.57,
    82: 2.42,
}
_DEBYE_WALLER_B = _MATLAB_DEBYE_WALLER_B

# Standard atomic weights in unified atomic mass units (Z = 1..92).
_ATOMIC_MASS: dict[int, float] = {
    1: 1.008, 2: 4.0026, 3: 6.94, 4: 9.0122, 5: 10.81,
    6: 12.011, 7: 14.007, 8: 15.999, 9: 18.998, 10: 20.180,
    11: 22.990, 12: 24.305, 13: 26.982, 14: 28.085, 15: 30.974,
    16: 32.06, 17: 35.45, 18: 39.948, 19: 39.098, 20: 40.078,
    21: 44.956, 22: 47.867, 23: 50.942, 24: 51.996, 25: 54.938,
    26: 55.845, 27: 58.933, 28: 58.693, 29: 63.546, 30: 65.38,
    31: 69.723, 32: 72.630, 33: 74.922, 34: 78.971, 35: 79.904,
    36: 83.798, 37: 85.468, 38: 87.62, 39: 88.906, 40: 91.224,
    41: 92.906, 42: 95.95, 43: 98.0, 44: 101.07, 45: 102.91,
    46: 106.42, 47: 107.87, 48: 112.41, 49: 114.82, 50: 118.71,
    51: 121.76, 52: 127.60, 53: 126.90, 54: 131.29, 55: 132.91,
    56: 137.33, 57: 138.91, 58: 140.12, 59: 140.91, 60: 144.24,
    61: 145.0, 62: 150.36, 63: 151.96, 64: 157.25, 65: 158.93,
    66: 162.50, 67: 164.93, 68: 167.26, 69: 168.93, 70: 173.05,
    71: 174.97, 72: 178.49, 73: 180.95, 74: 183.84, 75: 186.21,
    76: 190.23, 77: 192.22, 78: 195.08, 79: 196.97, 80: 200.59,
    81: 204.38, 82: 207.2, 83: 208.98, 84: 209.0, 85: 210.0,
    86: 222.0, 87: 223.0, 88: 226.0, 89: 227.0, 90: 232.04,
    91: 231.04, 92: 238.03,
}

# Representative elemental solid-state Debye temperatures Theta_D [K] (Z = 1..92).
# Compiled from standard crystallographic/solid-state tables (Kittel, CRC, Sears & Shelley).
_DEBYE_TEMPERATURE: dict[int, float] = {
    1: 110.0, 2: 28.0, 3: 344.0, 4: 1440.0, 5: 1250.0,
    6: 2230.0, 7: 83.0, 8: 91.0, 9: 100.0, 10: 75.0,
    11: 158.0, 12: 400.0, 13: 428.0, 14: 645.0, 15: 325.0,
    16: 200.0, 17: 115.0, 18: 93.0, 19: 91.0, 20: 230.0,
    21: 360.0, 22: 420.0, 23: 380.0, 24: 630.0, 25: 410.0,
    26: 470.0, 27: 445.0, 28: 450.0, 29: 343.0, 30: 327.0,
    31: 320.0, 32: 374.0, 33: 282.0, 34: 90.0, 35: 130.0,
    36: 72.0, 37: 56.0, 38: 147.0, 39: 280.0, 40: 291.0,
    41: 275.0, 42: 450.0, 43: 454.0, 44: 600.0, 45: 480.0,
    46: 274.0, 47: 225.0, 48: 209.0, 49: 108.0, 50: 200.0,
    51: 211.0, 52: 153.0, 53: 109.0, 54: 64.0, 55: 38.0,
    56: 110.0, 57: 142.0, 58: 135.0, 59: 140.0, 60: 159.0,
    61: 160.0, 62: 169.0, 63: 118.0, 64: 182.0, 65: 176.0,
    66: 210.0, 67: 190.0, 68: 188.0, 69: 200.0, 70: 120.0,
    71: 210.0, 72: 252.0, 73: 240.0, 74: 400.0, 75: 430.0,
    76: 500.0, 77: 420.0, 78: 240.0, 79: 165.0, 80: 71.9,
    81: 78.5, 82: 105.0, 83: 119.0, 84: 120.0, 85: 110.0,
    86: 65.0, 87: 38.0, 88: 90.0, 89: 124.0, 90: 163.0,
    91: 185.0, 92: 207.0,
}

# Room-temperature (293 K) crystallographic B factors [A^2] for oxides, semiconductors,
# and thin-film elements, preserving all 20 legacy Sears values exactly.
_REFERENCE_B_293: dict[int, float] = {
    **_MATLAB_DEBYE_WALLER_B,
    5: 0.35,   # B
    6: 0.20,   # C (diamond/graphitic solid)
    7: 0.50,   # N (nitrides)
    8: 0.55,   # O (oxides, e.g. MgO, Al2O3)
    12: 0.78,  # Mg
    15: 0.75,  # P
    16: 1.05,  # S
    20: 1.20,  # Ca
    21: 0.65,  # Sc
    22: 0.52,  # Ti
    25: 0.42,  # Mn
    27: 0.33,  # Co
    30: 0.92,  # Zn
    31: 0.68,  # Ga
    33: 0.56,  # As
    38: 1.10,  # Sr
    39: 0.60,  # Y
    40: 0.52,  # Zr
    44: 0.24,  # Ru
    45: 0.27,  # Rh
    49: 1.55,  # In
    50: 1.25,  # Sn
    51: 1.15,  # Sb
    52: 1.20,  # Te
    56: 1.25,  # Ba
    57: 0.95,  # La
    72: 0.40,  # Hf
    75: 0.22,  # Re
    76: 0.18,  # Os
    77: 0.22,  # Ir
    83: 2.15,  # Bi
}

_SYMBOL_TO_Z: dict[str, int] = {sym: idx + 1 for idx, sym in enumerate(ELEMENT_SYMBOLS)}


def _coerce_atomic_number(element: int | str | np.ndarray) -> int | None:
    if isinstance(element, str):
        symbol = element.strip()
        if not symbol:
            return None
        if symbol.isdigit():
            return int(symbol)
        if symbol not in _SYMBOL_TO_Z:
            raise ValueError(f"Unknown chemical element symbol: {element!r}")
        return _SYMBOL_TO_Z[symbol]
    z_values = np.atleast_1d(np.asarray(element, dtype=int))
    if len(z_values) != 1:
        return None
    return int(z_values[0])


def debye_integral_phi(x: float) -> float:
    """Evaluate the first Debye integral Phi_1(x) = (1/x) * int_0^x t / (e^t - 1) dt."""

    x_val = float(x)
    if x_val < 0.0:
        raise ValueError("Debye integral argument x must be non-negative")
    if x_val < 1e-6:
        return 1.0 - x_val / 4.0 + (x_val * x_val) / 36.0
    if x_val > 100.0:
        return float((np.pi * np.pi) / (6.0 * x_val))
    t = 0.5 * x_val * (_GAUSS_NODES_32 + 1.0)
    integrand = t / np.expm1(t)
    integral = 0.5 * x_val * float(np.dot(_GAUSS_WEIGHTS_32, integrand))
    return integral / x_val


def debye_waller_from_debye_temp(
    atomic_mass: float,
    debye_temp: float,
    temperature: float = _REF_TEMPERATURE_K,
) -> float:
    """Compute isotropic crystallographic B = 8*pi^2 <u^2> [A^2] from mass & Theta_D."""

    if atomic_mass <= 0.0 or debye_temp <= 0.0:
        raise ValueError("atomic_mass and debye_temp must be positive")
    if temperature < 0.0:
        raise ValueError("temperature must be non-negative")
    prefactor = _DEBYE_PREFACTOR_CONST / (float(atomic_mass) * float(debye_temp))
    if temperature == 0.0:
        return prefactor * 0.25
    x = float(debye_temp) / float(temperature)
    return prefactor * (0.25 + (float(temperature) / float(debye_temp)) * debye_integral_phi(x))


def debye_waller_prefactor(
    z: int | str | np.ndarray,
    *,
    temperature: float = _REF_TEMPERATURE_K,
    table: str = "full",
    static_u2: float = 0.0,
) -> float:
    """Return isotropic Debye-Waller B factor [A^2] for an element at temperature T [K].

    ``table="full"`` covers elements Z = 1..92 with quantum zero-point and thermal
    Debye scaling anchored to standard 293 K reference values.
    ``table="matlab"`` preserves the legacy 20-element MATLAB ``DB_prefactor`` table.
    """

    table_name = str(table).strip().lower()
    if table_name not in {"full", "matlab"}:
        raise ValueError("Debye-Waller table must be 'full' or 'matlab'")
    if temperature < 0.0:
        raise ValueError("temperature must be non-negative")
    if static_u2 < 0.0:
        raise ValueError("static_u2 must be non-negative")

    z_int = _coerce_atomic_number(z)
    if z_int is None:
        return 0.0

    static_b = 8.0 * (np.pi**2) * float(static_u2)
    if table_name == "matlab":
        return float(_MATLAB_DEBYE_WALLER_B.get(z_int, 0.0) + static_b)

    if z_int not in _ATOMIC_MASS or z_int not in _DEBYE_TEMPERATURE:
        return 0.0

    mass = _ATOMIC_MASS[z_int]
    theta_d = _DEBYE_TEMPERATURE[z_int]
    b_ref = _REFERENCE_B_293.get(z_int)
    if b_ref is None:
        b_thermal = debye_waller_from_debye_temp(mass, theta_d, temperature)
    elif temperature == _REF_TEMPERATURE_K:
        b_thermal = float(b_ref)
    else:
        b_model_293 = debye_waller_from_debye_temp(mass, theta_d, _REF_TEMPERATURE_K)
        b_model_t = debye_waller_from_debye_temp(mass, theta_d, temperature)
        b_thermal = float(b_ref) * (b_model_t / b_model_293)
    return float(b_thermal + static_b)


def debye_waller_info(
    z: int | str,
    *,
    temperature: float = _REF_TEMPERATURE_K,
    table: str = "full",
    static_u2: float = 0.0,
) -> dict[str, float | str | int]:
    """Return atomic Debye-Waller metadata, B(T) [A^2], and 1D RMS displacement [A]."""

    z_int = _coerce_atomic_number(z)
    if z_int is None or not 1 <= z_int <= len(ELEMENT_SYMBOLS):
        raise ValueError(f"Unsupported element identifier: {z!r}")
    b_factor = debye_waller_prefactor(
        z_int, temperature=temperature, table=table, static_u2=static_u2
    )
    rms_u = float(np.sqrt(max(0.0, b_factor) / (8.0 * np.pi**2)))
    return {
        "atomic_number": z_int,
        "symbol": ELEMENT_SYMBOLS[z_int - 1],
        "atomic_mass": float(_ATOMIC_MASS.get(z_int, 0.0)),
        "debye_temperature_K": float(_DEBYE_TEMPERATURE.get(z_int, 0.0)),
        "temperature_K": float(temperature),
        "table": str(table).strip().lower(),
        "B_A2": b_factor,
        "rms_displacement_A": rms_u,
    }
