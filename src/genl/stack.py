from __future__ import annotations

from itertools import product
import json
from pathlib import Path
from typing import Mapping

import numpy as np

from .background import centered_polynomial_background
from .convolution import gauss_conv
from .dynamic import (
    DynamicResult,
    DynamicWorkspace,
    build_dynamic_density_profile,
    calc_dynamic_density,
    roughness_distribution,
)
from .kinematic import Control, Instrument, Layer, calc_kinematic
from .paths import FORM_FACTOR_DIR, STRUCTURE_DIR, USER_STRUCTURE_DIR

STACK_FORMAT = "GenL sample stack"
STACK_VERSION = 1
_MAX_STACK_ROUGHNESS_REALIZATIONS = 125

_LAYER_DEFAULTS = {
    "dinterface": 0.0,
    "scale": 1.0,
    "area_scale": 1.0,
    "roughness": False,
    "sigma": 0.0,
    "bottom_strain_amplitude": 0.0,
    "bottom_strain_end": 0.0,
    "top_strain_amplitude": 0.0,
    "top_strain_end": 0.0,
}
_LAYER_TARGETS = {
    "unit_cells",
    "dinterface",
    "scale",
    "area_scale",
    "sigma",
    "bottom_strain_amplitude",
    "bottom_strain_end",
    "top_strain_amplitude",
    "top_strain_end",
}
_CALCULATION_DEFAULTS = {
    "resolution": 0.005,
    "intensity_scale": 1.0,
    "background_a": 0.0,
    "background_b": 0.0,
    "background_c": 0.0,
    "theta_m": 2.0,
    "polarization": 2,
    "vacuum_thickness": 5.0,
    "density_slices": 100,
    "density_max_q0": 30.0,
    "substrate_roughness": 0.0,
    "temperature": 293.0,
    "debye_waller_table": "full",
}


class StackDefinition:
    def __init__(self, path: Path, document: dict[str, object]) -> None:
        self.path = path
        self.document = document
        self._validate()

    @classmethod
    def load(cls, path: str | Path) -> StackDefinition:
        resolved = Path(path).expanduser().resolve()
        with resolved.open(encoding="utf-8") as handle:
            document = json.load(handle)
        if not isinstance(document, dict):
            raise ValueError("Superlattice definition must contain a JSON object")
        return cls(resolved, document)

    @property
    def name(self) -> str:
        return str(self.document["name"])

    @property
    def wavelength(self) -> float:
        return float(self.document.get("wavelength", 1.54056))

    @property
    def model(self) -> str:
        return str(self.document.get("model", "kinematic")).lower()

    @property
    def parameter_names(self) -> tuple[str, ...]:
        return tuple(str(item["target"]) for item in self._fit_parameters())

    @property
    def start(self) -> np.ndarray:
        values = []
        for item in self._fit_parameters():
            value = self._target_value(str(item["target"]))
            values.append(np.log10(value) if item.get("transform") == "log10" else value)
        return np.asarray(values, dtype=float)

    @property
    def bounds(self) -> np.ndarray:
        return np.asarray(
            [[float(item["min"]), float(item["max"])] for item in self._fit_parameters()],
            dtype=float,
        )

    def overrides(self, parameters: np.ndarray | None = None) -> dict[str, float]:
        values = self.start if parameters is None else np.asarray(parameters, dtype=float)
        specs = self._fit_parameters()
        if len(values) != len(specs):
            raise ValueError("Parameter vector does not match the superlattice fit definition")
        return {
            str(item["target"]): float(10.0**value if item.get("transform") == "log10" else value)
            for item, value in zip(specs, values)
        }

    def layers(
        self,
        parameters: np.ndarray | None = None,
        *,
        unit_cell_overrides: Mapping[str, float] | None = None,
        clear_roughness: bool = False,
    ) -> list[Layer]:
        overrides = self.overrides(parameters)
        if unit_cell_overrides:
            for key, count in unit_cell_overrides.items():
                overrides[f"{key}.unit_cells"] = float(count)
        substrate = self.document["substrate"]
        sequence = self.document["sequence"]
        layers = [
            self._make_layer("substrate", substrate, overrides, clear_roughness=clear_roughness)
        ]
        for _ in range(int(sequence["repetitions"])):
            for layer in sequence["layers"]:
                layers.append(
                    self._make_layer(
                        str(layer["name"]), layer, overrides, clear_roughness=clear_roughness
                    )
                )
        capping_layer = self.document.get("capping_layer")
        if capping_layer is not None:
            layers.append(
                self._make_layer(
                    "capping", capping_layer, overrides, clear_roughness=clear_roughness
                )
            )
        return layers

    def roughness_realizations(
        self, parameters: np.ndarray | None = None
    ) -> list[tuple[float, list[Layer]]]:
        """Expand species-level Gaussian thickness roughness into clean layer stacks."""

        overrides = self.overrides(parameters)
        rough_species: list[tuple[str, np.ndarray, np.ndarray]] = []
        for name, spec in self._layer_specs().items():
            sigma = float(overrides.get(f"{name}.sigma", spec.get("sigma", 0.0)))
            if sigma <= 0.0:
                continue
            if name == "substrate":
                n_sub = float(overrides.get("substrate.unit_cells", spec["unit_cells"]))
                if n_sub > 1000:
                    raise ValueError(
                        "Substrate thickness roughness is not supported for semi-infinite substrates; "
                        "use Substrate/interface roughness sigma (A) instead"
                    )
            n_cells = float(overrides.get(f"{name}.unit_cells", spec["unit_cells"]))
            n_values, weights = roughness_distribution(n_cells, sigma)
            rough_species.append((name, n_values, weights))

        if not rough_species:
            return [(1.0, self.layers(parameters, clear_roughness=True))]

        total = 1
        for _name, n_values, _weights in rough_species:
            total *= len(n_values)
        if total > _MAX_STACK_ROUGHNESS_REALIZATIONS:
            raise ValueError(
                f"Too many superlattice roughness realizations ({total}); "
                "reduce thickness sigma or number of simultaneously rough species"
            )

        realizations: list[tuple[float, list[Layer]]] = []
        for combo in product(
            *(
                zip([name] * len(n_values), n_values, weights)
                for name, n_values, weights in rough_species
            )
        ):
            weight = 1.0
            uc_overrides: dict[str, float] = {}
            for name, n_val, w in combo:
                weight *= float(w)
                uc_overrides[name] = float(n_val)
            realizations.append(
                (
                    weight,
                    self.layers(
                        parameters,
                        unit_cell_overrides=uc_overrides,
                        clear_roughness=True,
                    ),
                )
            )
        return realizations

    def calculation(self, parameters: np.ndarray | None = None) -> dict[str, object]:
        values = dict(_CALCULATION_DEFAULTS)
        values.update(self.document.get("calculation", {}))
        for target, value in self.overrides(parameters).items():
            prefix, field = target.split(".", 1)
            if prefix == "calculation":
                values[field] = value
        return values

    def resolved_document(self, parameters: np.ndarray | None = None) -> dict[str, object]:
        layers = self.layers(parameters)
        sequence = self.document["sequence"]
        names = ["substrate"] + [
            str(layer["name"])
            for _ in range(int(sequence["repetitions"]))
            for layer in sequence["layers"]
        ]
        capping_layer = self.document.get("capping_layer")
        if capping_layer is not None:
            names.append(str(capping_layer["name"]))
        return {
            "format": "GenL resolved sample stack",
            "version": STACK_VERSION,
            "source": str(self.path),
            "name": self.name,
            "model": self.model,
            "wavelength": self.wavelength,
            "fit_values": self.overrides(parameters),
            "calculation": self.calculation(parameters),
            "layers": [
                {
                    "index": index,
                    "name": name,
                    "filename": str(layer.filename),
                    "direction": layer.direction,
                    "unit_cells": layer.n,
                    "dinterface": layer.dinterface,
                    "scale": layer.scale,
                    "area_scale": layer.area_scale,
                    "roughness": layer.roughness,
                    "sigma": layer.sigma,
                    "bottom_strain_amplitude": layer.bottom_strain_amplitude,
                    "bottom_strain_end": layer.bottom_strain_end,
                    "top_strain_amplitude": layer.top_strain_amplitude,
                    "top_strain_end": layer.top_strain_end,
                }
                for index, (name, layer) in enumerate(zip(names, layers))
            ],
        }

    def _fit_parameters(self) -> list[dict[str, object]]:
        return list(self.document.get("fit_parameters", []))

    def _layer_specs(self) -> dict[str, Mapping[str, object]]:
        sequence = self.document["sequence"]
        specs = {"substrate": self.document["substrate"]}
        specs.update({str(layer["name"]): layer for layer in sequence["layers"]})
        if self.document.get("capping_layer") is not None:
            specs["capping"] = self.document["capping_layer"]
        return specs

    def _target_value(self, target: str) -> float:
        prefix, field = target.split(".", 1)
        if prefix == "calculation":
            calculation = dict(_CALCULATION_DEFAULTS)
            calculation.update(self.document.get("calculation", {}))
            return float(calculation[field])
        spec = self._layer_specs()[prefix]
        return float(spec[field] if field in spec else _LAYER_DEFAULTS[field])

    def _make_layer(
        self,
        name: str,
        spec: Mapping[str, object],
        overrides: Mapping[str, float],
        *,
        clear_roughness: bool = False,
    ) -> Layer:
        def value(field: str) -> object:
            return overrides.get(
                f"{name}.{field}",
                spec.get(field, _LAYER_DEFAULTS.get(field)),
            )

        sigma = 0.0 if clear_roughness else float(value("sigma"))
        roughness = False if clear_roughness else (bool(value("roughness")) or sigma > 0.0)
        raw_debye = spec.get("debye_waller")
        debye_waller: float | dict[str, float] | None
        if raw_debye is None:
            debye_waller = None
        elif isinstance(raw_debye, Mapping):
            debye_waller = {str(k): float(v) for k, v in raw_debye.items()}
        else:
            debye_waller = float(raw_debye)
        filename = str(spec["filename"])
        candidate = Path(filename)
        if not candidate.is_absolute() and not (STRUCTURE_DIR / candidate).is_file():
            user_candidate = USER_STRUCTURE_DIR / candidate
            if user_candidate.is_file():
                filename = str(user_candidate.resolve())
        return Layer(
            direction=int(spec["direction"]),
            n=float(value("unit_cells")),
            filename=filename,
            dinterface=float(value("dinterface")),
            scale=float(value("scale")),
            area_scale=float(value("area_scale")),
            roughness=roughness,
            sigma=sigma,
            bottom_strain_amplitude=float(value("bottom_strain_amplitude")),
            bottom_strain_end=float(value("bottom_strain_end")),
            top_strain_amplitude=float(value("top_strain_amplitude")),
            top_strain_end=float(value("top_strain_end")),
            debye_waller=debye_waller,
        )

    def _validate(self) -> None:
        if self.document.get("format") != STACK_FORMAT:
            raise ValueError(f"Superlattice file format must be '{STACK_FORMAT}'")
        if self.document.get("version") != STACK_VERSION:
            raise ValueError(
                f"Unsupported superlattice version: {self.document.get('version')}"
            )
        if not self.document.get("name"):
            raise ValueError("Superlattice definition requires a name")
        if self.model not in {"kinematic", "dynamic"}:
            raise ValueError("Superlattice model must be kinematic or dynamic")
        sequence = self.document.get("sequence")
        if not isinstance(sequence, dict) or int(sequence.get("repetitions", 0)) < 1:
            raise ValueError("Superlattice sequence requires at least one repetition")
        sequence_layers = sequence.get("layers")
        if not isinstance(sequence_layers, list) or not sequence_layers:
            raise ValueError("Superlattice sequence requires at least one layer")
        names = [str(layer.get("name", "")) for layer in sequence_layers]
        if (
            not all(names)
            or len(names) != len(set(names))
            or {"substrate", "capping", "calculation"}.intersection(names)
        ):
            raise ValueError("Sequence layer names must be non-empty and unique")
        capping_layer = self.document.get("capping_layer")
        if capping_layer is not None:
            if not isinstance(capping_layer, dict) or not capping_layer.get("name"):
                raise ValueError("Capping layer must define a name")
            if str(capping_layer["name"]) in names:
                raise ValueError("Capping layer name must differ from repeated layer names")
        for name, spec in self._layer_specs().items():
            if "filename" not in spec or "direction" not in spec or "unit_cells" not in spec:
                raise ValueError(f"Layer '{name}' requires filename, direction, and unit_cells")
            if int(spec["direction"]) not in (1, 2, 3) or float(spec["unit_cells"]) <= 0:
                raise ValueError(f"Layer '{name}' has invalid direction or unit-cell count")
            poscar = Path(str(spec["filename"]))
            if not poscar.is_absolute():
                bundled_candidate = STRUCTURE_DIR / poscar
                user_candidate = USER_STRUCTURE_DIR / poscar
                poscar = bundled_candidate if bundled_candidate.is_file() else user_candidate
            if not poscar.is_file():
                raise ValueError(f"Layer '{name}' structure file not found: {poscar}")
        calculation_cfg = self.document.get("calculation", {})
        if isinstance(calculation_cfg, Mapping):
            temp_val = float(calculation_cfg.get("temperature", 293.0))
            if temp_val < 0.0:
                raise ValueError("Calculation temperature must be non-negative")
            table_val = str(calculation_cfg.get("debye_waller_table", "full")).strip().lower()
            if table_val not in {"full", "matlab"}:
                raise ValueError("Calculation debye_waller_table must be 'full' or 'matlab'")
        valid_targets = {
            *(f"{name}.{field}" for name in self._layer_specs() for field in _LAYER_TARGETS),
            *(
                f"calculation.{field}"
                for field in _CALCULATION_DEFAULTS
                if field != "debye_waller_table"
            ),
        }
        for parameter in self._fit_parameters():
            target = str(parameter.get("target", ""))
            if target not in valid_targets:
                raise ValueError(f"Unknown fit target: {target}")
            if parameter.get("transform") not in (None, "log10"):
                raise ValueError(f"Unsupported transform for {target}")
            minimum, maximum = float(parameter["min"]), float(parameter["max"])
            start = self._target_value(target)
            if parameter.get("transform") == "log10":
                if start <= 0:
                    raise ValueError(f"Log-transformed fit target must be positive: {target}")
                start = np.log10(start)
            if minimum > maximum or not minimum <= start <= maximum:
                raise ValueError(f"Invalid bounds for {target}")


class StackModel:
    def __init__(
        self,
        definition: StackDefinition,
        twotheta: np.ndarray,
        observed: np.ndarray | None = None,
        model: str | None = None,
        workspace: DynamicWorkspace | None = None,
    ) -> None:
        self.definition = definition
        self.twotheta = np.asarray(twotheta, dtype=float)
        self.observed = None if observed is None else np.asarray(observed, dtype=float)
        self.model = (model or definition.model).lower()
        if self.model not in {"kinematic", "dynamic"}:
            raise ValueError("Superlattice model must be kinematic or dynamic")
        if self.observed is not None and self.observed.shape != self.twotheta.shape:
            raise ValueError("Observed data must match the 2theta array")
        self.q = 4.0 * np.pi / definition.wavelength * np.sin(np.deg2rad(self.twotheta / 2.0))
        self.workspace = workspace if workspace is not None else DynamicWorkspace()
        self.last_dynamic_result: DynamicResult | None = None
        self._last_dynamic_z: np.ndarray | None = None
        self._last_dynamic_rho_e: np.ndarray | None = None
        self._last_kinematic_state: tuple[list[tuple[float, list[Layer]]], dict[str, object]] | None = None
        self._cached_kinematic_density: tuple[np.ndarray, np.ndarray] | None = None

    def _ensure_kinematic_density(self) -> tuple[np.ndarray, np.ndarray] | None:
        if self._cached_kinematic_density is not None:
            return self._cached_kinematic_density
        if self._last_kinematic_state is None:
            return None
        realizations, calculation = self._last_kinematic_state
        q_max = float(np.max(np.abs(self.q))) if self.q.size else 0.0
        vacuum = float(calculation["vacuum_thickness"])
        slices = int(calculation["density_slices"])
        max_q0 = float(calculation["density_max_q0"])
        temperature = float(calculation.get("temperature", 293.0))
        debye_table = str(calculation.get("debye_waller_table", "full"))
        if len(realizations) == 1:
            z, rho_e, _diag = build_dynamic_density_profile(
                self.definition.wavelength,
                realizations[0][1],
                poscar_dir=STRUCTURE_DIR,
                form_factor_dir=FORM_FACTOR_DIR,
                vacuum_thick=vacuum,
                slices=slices,
                max_q0=max_q0,
                workspace=self.workspace,
                q_data_max=q_max,
                temperature=temperature,
                debye_waller_table=debye_table,
            )
            self._cached_kinematic_density = (z, rho_e)
            return self._cached_kinematic_density

        profiles = [
            (
                weight,
                *build_dynamic_density_profile(
                    self.definition.wavelength,
                    layers,
                    poscar_dir=STRUCTURE_DIR,
                    form_factor_dir=FORM_FACTOR_DIR,
                    vacuum_thick=vacuum,
                    slices=slices,
                    max_q0=max_q0,
                    workspace=self.workspace,
                    q_data_max=q_max,
                    temperature=temperature,
                    debye_waller_table=debye_table,
                )[:2],
            )
            for weight, layers in realizations
        ]
        longest = max(profiles, key=lambda item: len(item[1]))
        z_out = longest[1]
        rho_out = np.zeros_like(longest[2])
        for weight, _z_i, rho_i in profiles:
            rho_out[: len(rho_i)] += weight * rho_i
        self._cached_kinematic_density = (z_out, rho_out)
        return self._cached_kinematic_density

    @property
    def last_z(self) -> np.ndarray | None:
        if self.model == "dynamic":
            if self._last_dynamic_z is not None:
                return self._last_dynamic_z
            return None if self.last_dynamic_result is None else self.last_dynamic_result.z
        density = self._ensure_kinematic_density()
        return None if density is None else density[0]

    @property
    def last_rho_e(self) -> np.ndarray | None:
        if self.model == "dynamic":
            if self._last_dynamic_rho_e is not None:
                return self._last_dynamic_rho_e
            return None if self.last_dynamic_result is None else self.last_dynamic_result.rho_e
        density = self._ensure_kinematic_density()
        return None if density is None else density[1]

    def predict(self, parameters: np.ndarray | None = None) -> np.ndarray:
        realizations = self.definition.roughness_realizations(parameters)
        calculation = self.definition.calculation(parameters)
        pol = int(calculation["polarization"])
        theta_m = float(calculation["theta_m"])
        temperature = float(calculation.get("temperature", 293.0))
        debye_table = str(calculation.get("debye_waller_table", "full"))
        control = Control(
            pol=pol,
            model=self.model,
            temperature=temperature,
            debye_waller_table=debye_table,
        )
        instrument = Instrument(theta_m=theta_m, theta=self.twotheta / 2.0)

        if self.model == "dynamic":
            self._last_kinematic_state = None
            self._cached_kinematic_density = None
            if len(realizations) == 1:
                self.last_dynamic_result = calc_dynamic_density(
                    self.q,
                    self.definition.wavelength,
                    realizations[0][1],
                    control,
                    instrument,
                    poscar_dir=STRUCTURE_DIR,
                    form_factor_dir=FORM_FACTOR_DIR,
                    vacuum_thick=float(calculation["vacuum_thickness"]),
                    slices=int(calculation["density_slices"]),
                    max_q0=float(calculation["density_max_q0"]),
                    propagation_backend="reflection",
                    workspace=self.workspace,
                )
                self._last_dynamic_z = self.last_dynamic_result.z
                self._last_dynamic_rho_e = self.last_dynamic_result.rho_e
                scattering = self.last_dynamic_result.refl
            else:
                results = [
                    (
                        weight,
                        calc_dynamic_density(
                            self.q,
                            self.definition.wavelength,
                            layers,
                            control,
                            instrument,
                            poscar_dir=STRUCTURE_DIR,
                            form_factor_dir=FORM_FACTOR_DIR,
                            vacuum_thick=float(calculation["vacuum_thickness"]),
                            slices=int(calculation["density_slices"]),
                            max_q0=float(calculation["density_max_q0"]),
                            propagation_backend="reflection",
                            workspace=self.workspace,
                        ),
                    )
                    for weight, layers in realizations
                ]
                longest = max(results, key=lambda item: len(item[1].z))[1]
                self.last_dynamic_result = longest
                rho_e = np.zeros_like(longest.rho_e)
                for weight, result in results:
                    rho_e[: len(result.rho_e)] += weight * result.rho_e
                self._last_dynamic_z = longest.z
                self._last_dynamic_rho_e = rho_e
                if pol == 0:
                    amp = sum(weight * result.amplitude_s for weight, result in results)  # type: ignore[arg-type]
                    scattering = np.abs(amp) ** 2
                elif pol == 1:
                    amp = sum(weight * result.amplitude_p for weight, result in results)  # type: ignore[arg-type]
                    scattering = np.abs(amp) ** 2
                elif pol == 2:
                    amp_s = sum(weight * result.amplitude_s for weight, result in results)  # type: ignore[arg-type]
                    amp_p = sum(weight * result.amplitude_p for weight, result in results)  # type: ignore[arg-type]
                    mono = np.cos(np.deg2rad(theta_m * 2.0)) ** 2
                    scattering = (np.abs(amp_s) ** 2 + mono * np.abs(amp_p) ** 2) / (1.0 + mono)
                else:
                    raise ValueError("control.pol must be 0, 1, or 2")
        else:
            self.last_dynamic_result = None
            self._last_dynamic_z = None
            self._last_dynamic_rho_e = None
            self._last_kinematic_state = (realizations, calculation)
            self._cached_kinematic_density = None
            if len(realizations) == 1:
                scattering = calc_kinematic(
                    self.q,
                    self.definition.wavelength,
                    realizations[0][1],
                    control,
                    instrument,
                    poscar_dir=STRUCTURE_DIR,
                    form_factor_dir=FORM_FACTOR_DIR,
                    absorption=True,
                ).refl
            else:
                amplitudes = [
                    weight
                    * calc_kinematic(
                        self.q,
                        self.definition.wavelength,
                        layers,
                        control,
                        instrument,
                        poscar_dir=STRUCTURE_DIR,
                        form_factor_dir=FORM_FACTOR_DIR,
                        absorption=True,
                    ).amplitude
                    for weight, layers in realizations
                ]
                scattering = np.abs(sum(amplitudes)) ** 2  # type: ignore[arg-type]

        substrate_roughness = float(calculation.get("substrate_roughness", 0.0))
        if substrate_roughness > 0.0:
            scattering = scattering * np.exp(-((self.q * substrate_roughness) ** 2))
        broadened = gauss_conv(self.q, scattering, float(calculation["resolution"]))
        return (
            float(calculation["intensity_scale"]) * broadened
            + centered_polynomial_background(
                self.q,
                float(calculation["background_a"]),
                float(calculation["background_b"]),
                float(calculation["background_c"]),
            )
        )

    def residual_vector(self, parameters: np.ndarray) -> np.ndarray:
        if self.observed is None or not np.any(self.observed > 0):
            raise ValueError("Positive experimental intensities are required for fitting")
        predicted = self.predict(parameters)
        if not np.all(np.isfinite(predicted)):
            return np.full_like(predicted, np.inf)
        floor = max(float(np.min(self.observed[self.observed > 0])) * 0.1, 1e-12)
        return np.log10(np.maximum(predicted, floor)) - np.log10(
            np.maximum(self.observed, floor)
        )

    def objective(self, parameters: np.ndarray) -> float:
        return float(np.mean(np.abs(self.residual_vector(parameters))))
