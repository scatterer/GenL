from __future__ import annotations

from pathlib import Path
import re

import numpy as np

from .form_factors import ELEMENT_SYMBOLS
from .poscar import PoscarStructure

_VALID_SYMBOLS = set(ELEMENT_SYMBOLS)
_SYMBOL_LOWER_MAP = {sym.lower(): sym for sym in ELEMENT_SYMBOLS}
_FLOAT_WITH_ESDS = re.compile(r"\([^)]*\)")
_SYMOP_TOKEN = re.compile(r"([+-]?)([^+-]+)")


def _parse_cif_float(token: str) -> float:
    cleaned = _FLOAT_WITH_ESDS.sub("", token.strip())
    if cleaned in {".", "?"} or not cleaned:
        raise ValueError(f"Missing numeric value in CIF: {token!r}")
    return float(cleaned)


def _normalize_element_symbol(raw: str) -> str:
    text = raw.strip()
    if not text or text in {".", "?"}:
        raise ValueError(f"Missing atom symbol in CIF: {raw!r}")
    letters_match = re.match(r"^([A-Za-z]+)", text)
    if not letters_match:
        raise ValueError(f"Could not extract chemical element from CIF token: {raw!r}")
    letters = letters_match.group(1)
    # Try exact case first (1- or 2-letter symbol), then case-insensitive fallback.
    for length in (2, 1):
        if len(letters) >= length:
            candidate = letters[:length]
            if candidate in _VALID_SYMBOLS:
                return candidate
    for length in (2, 1):
        if len(letters) >= length:
            mapped = _SYMBOL_LOWER_MAP.get(letters[:length].lower())
            if mapped is not None:
                return mapped
    raise ValueError(f"Unknown chemical element in CIF: {raw!r}")


def _tokenize_cif(text: str) -> list[str]:
    tokens: list[str] = []
    lines = text.splitlines()
    i = 0
    n_lines = len(lines)
    while i < n_lines:
        line = lines[i]
        if line.startswith(";"):
            block_lines = [line[1:]]
            i += 1
            while i < n_lines and not lines[i].startswith(";"):
                block_lines.append(lines[i])
                i += 1
            if i < n_lines and lines[i].startswith(";"):
                i += 1
            tokens.append("\n".join(block_lines).strip())
            continue

        pos = 0
        length = len(line)
        while pos < length:
            ch = line[pos]
            if ch.isspace():
                pos += 1
                continue
            if ch == "#":
                break
            if ch in {"'", '"'}:
                quote = ch
                pos += 1
                start = pos
                while pos < length:
                    if line[pos] == quote and (
                        pos + 1 == length or line[pos + 1].isspace()
                    ):
                        break
                    pos += 1
                tokens.append(line[start:pos])
                if pos < length and line[pos] == quote:
                    pos += 1
                continue
            start = pos
            while pos < length and not line[pos].isspace():
                pos += 1
            tokens.append(line[start:pos])
        i += 1
    return tokens


def _parse_cif_blocks(tokens: list[str]) -> list[tuple[dict[str, str], list[tuple[list[str], list[list[str]]]]]]:
    blocks: list[tuple[dict[str, str], list[tuple[list[str], list[list[str]]]]]] = []
    scalars: dict[str, str] = {}
    loops: list[tuple[list[str], list[list[str]]]] = []
    idx = 0
    n = len(tokens)

    def push_block() -> None:
        if scalars or loops:
            blocks.append((dict(scalars), list(loops)))
            scalars.clear()
            loops.clear()

    while idx < n:
        tok = tokens[idx]
        low = tok.lower()
        if low.startswith("data_"):
            push_block()
            idx += 1
            continue
        if low == "loop_":
            idx += 1
            headers: list[str] = []
            while idx < n and tokens[idx].startswith("_"):
                headers.append(tokens[idx].lower())
                idx += 1
            rows: list[list[str]] = []
            if headers:
                width = len(headers)
                row: list[str] = []
                while idx < n:
                    nxt = tokens[idx]
                    nxt_low = nxt.lower()
                    if nxt.startswith("_") or nxt_low == "loop_" or nxt_low.startswith("data_"):
                        break
                    row.append(nxt)
                    idx += 1
                    if len(row) == width:
                        rows.append(row)
                        row = []
            loops.append((headers, rows))
            continue
        if tok.startswith("_"):
            tag = low
            if idx + 1 < n and not tokens[idx + 1].startswith("_"):
                scalars[tag] = tokens[idx + 1]
                idx += 2
            else:
                idx += 1
            continue
        idx += 1
    push_block()
    return blocks


def _parse_symop_axis(expr: str) -> tuple[np.ndarray, float]:
    compact = expr.replace(" ", "").lower()
    if not compact:
        raise ValueError(f"Empty CIF symmetry operation component: {expr!r}")
    row = np.zeros(3, dtype=float)
    shift = 0.0
    pos = 0
    for match in _SYMOP_TOKEN.finditer(compact):
        if match.start() != pos:
            raise ValueError(f"Invalid CIF symmetry expression: {expr!r}")
        pos = match.end()
        sign = -1.0 if match.group(1) == "-" else 1.0
        term = match.group(2)
        if not term:
            raise ValueError(f"Invalid CIF symmetry term in {expr!r}")
        if term[-1] in {"x", "y", "z"}:
            axis_idx = {"x": 0, "y": 1, "z": 2}[term[-1]]
            coeff_part = term[:-1].rstrip("*")
            if not coeff_part:
                coeff = 1.0
            elif "/" in coeff_part:
                num, den = coeff_part.split("/", 1)
                coeff = float(num) / float(den)
            else:
                coeff = float(coeff_part)
            row[axis_idx] += sign * coeff
        elif "/" in term:
            num, den = term.split("/", 1)
            shift += sign * (float(num) / float(den))
        else:
            shift += sign * float(term)
    if pos != len(compact):
        raise ValueError(f"Could not parse CIF symmetry operation component: {expr!r}")
    return row, shift


def _parse_symop(expr: str) -> tuple[np.ndarray, np.ndarray]:
    parts = expr.split(",")
    if len(parts) != 3:
        raise ValueError(f"CIF symmetry operation must have 3 components: {expr!r}")
    mat = np.zeros((3, 3), dtype=float)
    trans = np.zeros(3, dtype=float)
    for axis_idx, part in enumerate(parts):
        row, shift = _parse_symop_axis(part)
        mat[axis_idx] = row
        trans[axis_idx] = shift
    return mat, trans


def _cell_vectors_from_parameters(
    a: float,
    b: float,
    c: float,
    alpha_deg: float,
    beta_deg: float,
    gamma_deg: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if a <= 0.0 or b <= 0.0 or c <= 0.0:
        raise ValueError("CIF unit-cell lengths must be positive")
    alpha = np.deg2rad(alpha_deg)
    beta = np.deg2rad(beta_deg)
    gamma = np.deg2rad(gamma_deg)
    cos_alpha = float(np.cos(alpha))
    cos_beta = float(np.cos(beta))
    cos_gamma = float(np.cos(gamma))
    sin_gamma = float(np.sin(gamma))
    if sin_gamma <= 1e-12:
        raise ValueError("CIF unit-cell gamma angle is degenerate")
    a1 = np.array([a, 0.0, 0.0], dtype=float)
    a2 = np.array([b * cos_gamma, b * sin_gamma, 0.0], dtype=float)
    c_x = c * cos_beta
    c_y = c * (cos_alpha - cos_beta * cos_gamma) / sin_gamma
    c_z_sq = c * c - c_x * c_x - c_y * c_y
    if c_z_sq <= 1e-12:
        raise ValueError("CIF unit-cell angles yield zero cell volume")
    a3 = np.array([c_x, c_y, float(np.sqrt(c_z_sq))], dtype=float)
    return a1, a2, a3


def parse_cif_text(text: str, source_name: str = "<cif>") -> PoscarStructure:
    """Parse CIF text, apply symmetry operations, and return a ``PoscarStructure``."""

    blocks = _parse_cif_blocks(_tokenize_cif(text))
    if not blocks:
        raise ValueError(f"No CIF data block found in {source_name}")

    chosen: tuple[dict[str, str], list[tuple[list[str], list[list[str]]]]] | None = None
    for scalars, loops in blocks:
        has_cell = "_cell_length_a" in scalars
        has_sites = any(
            "_atom_site_fract_x" in headers for headers, _rows in loops
        )
        if has_cell and has_sites:
            chosen = (scalars, loops)
            break
    if chosen is None:
        raise ValueError(
            f"CIF source {source_name} must define unit-cell parameters and _atom_site_fract_x/y/z"
        )
    scalars, loops = chosen

    a = _parse_cif_float(scalars["_cell_length_a"])
    b = _parse_cif_float(scalars["_cell_length_b"])
    c = _parse_cif_float(scalars["_cell_length_c"])
    alpha = _parse_cif_float(scalars.get("_cell_angle_alpha", "90"))
    beta = _parse_cif_float(scalars.get("_cell_angle_beta", "90"))
    gamma = _parse_cif_float(scalars.get("_cell_angle_gamma", "90"))
    a1, a2, a3 = _cell_vectors_from_parameters(a, b, c, alpha, beta, gamma)
    lattice = np.vstack((a1, a2, a3))

    symops: list[tuple[np.ndarray, np.ndarray]] = []
    for headers, rows in loops:
        sym_col = None
        for tag in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"):
            if tag in headers:
                sym_col = headers.index(tag)
                break
        if sym_col is not None:
            symops = [_parse_symop(row[sym_col]) for row in rows]
            break
    if not symops:
        symops = [(np.eye(3, dtype=float), np.zeros(3, dtype=float))]

    atom_headers: list[str] | None = None
    atom_rows: list[list[str]] = []
    for headers, rows in loops:
        if (
            "_atom_site_fract_x" in headers
            and "_atom_site_fract_y" in headers
            and "_atom_site_fract_z" in headers
        ):
            atom_headers = headers
            atom_rows = rows
            break
    if atom_headers is None or not atom_rows:
        raise ValueError(f"CIF source {source_name} contains no fractional atomic sites")

    ix = atom_headers.index("_atom_site_fract_x")
    iy = atom_headers.index("_atom_site_fract_y")
    iz = atom_headers.index("_atom_site_fract_z")
    i_type = (
        atom_headers.index("_atom_site_type_symbol")
        if "_atom_site_type_symbol" in atom_headers
        else None
    )
    i_label = (
        atom_headers.index("_atom_site_label")
        if "_atom_site_label" in atom_headers
        else None
    )
    if i_type is None and i_label is None:
        raise ValueError(
            f"CIF source {source_name} must define _atom_site_type_symbol or _atom_site_label"
        )

    positions_by_element: dict[str, list[np.ndarray]] = {}
    for row in atom_rows:
        sym_raw = row[i_type] if i_type is not None else row[i_label]  # type: ignore[index]
        if sym_raw in {".", "?"} and i_label is not None:
            sym_raw = row[i_label]
        element = _normalize_element_symbol(sym_raw)
        frac = np.array(
            [
                _parse_cif_float(row[ix]),
                _parse_cif_float(row[iy]),
                _parse_cif_float(row[iz]),
            ],
            dtype=float,
        )
        bucket = positions_by_element.setdefault(element, [])
        for rot, trans in symops:
            img = np.mod(rot @ frac + trans, 1.0)
            img = np.where(np.isclose(img, 1.0, atol=1e-7), 0.0, img)
            if bucket:
                existing = np.asarray(bucket, dtype=float)
                diff = (img - existing) - np.round(img - existing)
                cart_diff = diff @ lattice
                if np.any(np.sum(cart_diff * cart_diff, axis=1) < 1e-6):
                    continue
            bucket.append(img)

    types = tuple(positions_by_element.keys())
    type_counts = np.array([len(positions_by_element[el]) for el in types], dtype=int)
    positions = np.vstack([np.asarray(positions_by_element[el], dtype=float) for el in types])
    return PoscarStructure(types, type_counts, positions, a1, a2, a3)


def read_cif(filename: str | Path, cif_dir: str | Path | None = None) -> PoscarStructure:
    """Read a CIF crystal structure, apply symmetry operations, and return a ``PoscarStructure``."""

    path = Path(filename)
    if cif_dir is not None and not path.is_absolute():
        path = Path(cif_dir) / path
    return parse_cif_text(path.read_text(encoding="utf-8", errors="replace"), source_name=str(path))


def format_cif_text(
    structure: PoscarStructure,
    *,
    title: str = "GenL",
) -> str:
    """Format a ``PoscarStructure`` as P1 CIF text."""

    a = float(np.linalg.norm(structure.a1))
    b = float(np.linalg.norm(structure.a2))
    c = float(np.linalg.norm(structure.a3))

    def angle_deg(u: np.ndarray, v: np.ndarray, lu: float, lv: float) -> float:
        if lu <= 0.0 or lv <= 0.0:
            return 90.0
        return float(np.rad2deg(np.arccos(np.clip(np.dot(u, v) / (lu * lv), -1.0, 1.0))))

    alpha = angle_deg(structure.a2, structure.a3, b, c)
    beta = angle_deg(structure.a1, structure.a3, a, c)
    gamma = angle_deg(structure.a1, structure.a2, a, b)

    safe_block = re.sub(r"[^A-Za-z0-9_]", "_", title).strip("_") or "GenL"
    lines = [
        f"data_{safe_block}",
        f"_cell_length_a    {a:.8f}",
        f"_cell_length_b    {b:.8f}",
        f"_cell_length_c    {c:.8f}",
        f"_cell_angle_alpha {alpha:.6f}",
        f"_cell_angle_beta  {beta:.6f}",
        f"_cell_angle_gamma {gamma:.6f}",
        "_symmetry_space_group_name_H-M 'P 1'",
        "_space_group_IT_number 1",
        "loop_",
        " _space_group_symop_operation_xyz",
        " 'x, y, z'",
        "loop_",
        " _atom_site_label",
        " _atom_site_type_symbol",
        " _atom_site_fract_x",
        " _atom_site_fract_y",
        " _atom_site_fract_z",
        " _atom_site_occupancy",
    ]
    cursor = 0
    for element, count in zip(structure.types, structure.type_counts):
        for idx in range(int(count)):
            fx, fy, fz = structure.positions[cursor]
            lines.append(
                f" {element}{idx + 1:<4d} {element:<3s} {fx:12.8f} {fy:12.8f} {fz:12.8f} 1.0000"
            )
            cursor += 1
    return "\n".join(lines) + "\n"


def write_cif(
    structure: PoscarStructure,
    output_path: str | Path,
    *,
    title: str = "GenL",
) -> Path:
    """Write a ``PoscarStructure`` as a P1 CIF file."""

    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(format_cif_text(structure, title=title), encoding="utf-8")
    return path
