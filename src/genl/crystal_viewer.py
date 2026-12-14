from __future__ import annotations

import os
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Callable

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from .cif import format_cif_text, parse_cif_text, write_cif
from .crystal import ProjectedStructure, project_structure, write_genl_projection
from .form_factors import ELEMENT_SYMBOLS
from .paths import STRUCTURE_DIR, USER_STRUCTURE_DIR, writable_structure_save_dir
from .poscar import (
    PoscarStructure,
    format_poscar_text,
    parse_poscar_text,
    read_poscar,
    write_poscar,
)

_ELEMENT_COLORS = (
    "#D9272E",
    "#2563EB",
    "#0F766E",
    "#B7791F",
    "#7C3AED",
    "#0891B2",
    "#4B5563",
)


def available_poscar_files(structure_dir: Path = STRUCTURE_DIR) -> tuple[str, ...]:
    """Return available bundled VASP and CIF structure filenames sorted alphabetically."""

    names: set[str] = set()
    search_dirs = [structure_dir]
    if structure_dir == STRUCTURE_DIR and USER_STRUCTURE_DIR.is_dir():
        search_dirs.append(USER_STRUCTURE_DIR)
    for directory in search_dirs:
        if not directory.is_dir():
            continue
        for pattern in ("*.vasp", "*.cif"):
            for path in directory.glob(pattern):
                names.add(path.name)
    return tuple(sorted(names))


available_structure_files = available_poscar_files


def resolve_poscar_path(
    filename: str | Path,
    structure_dir: Path = STRUCTURE_DIR,
) -> Path:
    """Resolve a bundled, user-library, or explicit crystal structure path."""

    path = Path(filename).expanduser()
    if not path.is_absolute():
        for directory in (structure_dir, USER_STRUCTURE_DIR):
            candidate = directory / path
            if candidate.exists():
                return candidate.resolve()
    return path.resolve()


def _cell_parameters(structure: PoscarStructure) -> tuple[float, float, float, float, float, float]:
    a1, a2, a3 = structure.a1, structure.a2, structure.a3
    a = float(np.linalg.norm(a1))
    b = float(np.linalg.norm(a2))
    c = float(np.linalg.norm(a3))

    def angle(u: np.ndarray, v: np.ndarray, lu: float, lv: float) -> float:
        if lu <= 0.0 or lv <= 0.0:
            return 90.0
        cosine = float(np.clip(np.dot(u, v) / (lu * lv), -1.0, 1.0))
        return float(np.rad2deg(np.arccos(cosine)))

    alpha = angle(a2, a3, b, c)
    beta = angle(a1, a3, a, c)
    gamma = angle(a1, a2, a, b)
    return a, b, c, alpha, beta, gamma


def format_poscar_summary(path: Path, structure: PoscarStructure) -> str:
    """Format a readable crystallographic summary for a parsed POSCAR structure."""

    a, b, c, alpha, beta, gamma = _cell_parameters(structure)
    species = ", ".join(
        f"{sym}: {int(cnt)}" for sym, cnt in zip(structure.types, structure.type_counts)
    )
    return (
        f"File: {path.name} ({path})\n"
        f"Species ({int(np.sum(structure.type_counts))} atoms): {species}\n"
        f"Lattice lengths: a = {a:.5f} Å, b = {b:.5f} Å, c = {c:.5f} Å\n"
        f"Lattice angles: α = {alpha:.3f}°, β = {beta:.3f}°, γ = {gamma:.3f}°\n"
        f"Cell volume: {structure.volume:.5f} Å³\n"
        f"a1 = [{structure.a1[0]:.5f}, {structure.a1[1]:.5f}, {structure.a1[2]:.5f}]\n"
        f"a2 = [{structure.a2[0]:.5f}, {structure.a2[1]:.5f}, {structure.a2[2]:.5f}]\n"
        f"a3 = [{structure.a3[0]:.5f}, {structure.a3[1]:.5f}, {structure.a3[2]:.5f}]"
    )


def build_projection_poscar_text(projected: ProjectedStructure) -> str:
    """Render the synthetic GenL projection POSCAR text for previewing."""

    side = float(np.sqrt(projected.area))
    lines = [
        (
            f"GenL projection "
            f"({projected.hkl[0]} {projected.hkl[1]} {projected.hkl[2]})"
        ),
        "1.0",
        f"{side:.12f} 0.000000000000 0.000000000000",
        f"0.000000000000 {side:.12f} 0.000000000000",
        f"0.000000000000 0.000000000000 {projected.period:.12f}",
        " ".join(projected.source.types),
        " ".join(str(int(v)) for v in projected.source.type_counts),
        "Direct",
    ]
    for z_val in projected.z:
        lines.append(
            f"0.000000000000 0.000000000000 {z_val / projected.period:.12f}"
        )
    return "\n".join(lines) + "\n"


def _plane_polygon_vertices(
    lattice: np.ndarray,
    hkl: tuple[int, int, int],
    phase_offset: float = 0.5,
) -> np.ndarray | None:
    """Compute sorted intersection polygon of h*u + k*v + l*w = phase_offset with [0,1]^3."""

    normal = np.asarray(hkl, dtype=float)
    edges = [
        (np.array([u0, v0, w0], dtype=float), np.array([u1, v1, w1], dtype=float))
        for u0 in (0, 1)
        for v0 in (0, 1)
        for w0 in (0, 1)
        for u1, v1, w1 in ((1, v0, w0), (u0, 1, w0), (u0, v0, 1))
        if (u0, v0, w0) < (u1, v1, w1)
    ]
    points_frac: list[np.ndarray] = []
    for p0, p1 in edges:
        d0 = float(np.dot(normal, p0) - phase_offset)
        d1 = float(np.dot(normal, p1) - phase_offset)
        if abs(d0) < 1e-9 and abs(d1) < 1e-9:
            points_frac.extend((p0, p1))
        elif abs(d0) < 1e-9:
            points_frac.append(p0)
        elif abs(d1) < 1e-9:
            points_frac.append(p1)
        elif d0 * d1 < 0.0:
            t = -d0 / (d1 - d0)
            points_frac.append(p0 + t * (p1 - p0))

    if len(points_frac) < 3:
        return None
    unique: list[np.ndarray] = []
    for pt in points_frac:
        if not any(np.linalg.norm(pt - existing) < 1e-6 for existing in unique):
            unique.append(pt)
    if len(unique) < 3:
        return None

    cart = np.asarray(unique, dtype=float) @ lattice
    center = np.mean(cart, axis=0)
    reciprocal = 2.0 * np.pi * np.linalg.inv(lattice).T
    g_vec = normal @ reciprocal
    g_norm = np.linalg.norm(g_vec)
    if g_norm == 0.0:
        return None
    n_hat = g_vec / g_norm
    ref = cart[0] - center
    ref_norm = np.linalg.norm(ref)
    if ref_norm == 0.0:
        return None
    e1 = ref / ref_norm
    e2 = np.cross(n_hat, e1)
    angles = np.arctan2((cart - center) @ e2, (cart - center) @ e1)
    return cart[np.argsort(angles)]


class VaspCrystalDialog(tk.Toplevel):
    """Interactive VASP/POSCAR viewer and visual (hkl) crystal projection builder."""

    def __init__(
        self,
        parent: tk.Misc,
        initial_filename: str | Path | None = None,
        *,
        on_select_structure: Callable[[str, int | None], None] | None = None,
        on_structures_changed: Callable[[], None] | None = None,
    ) -> None:
        super().__init__(parent)
        self.title("GenL: Crystal Structure Viewer & Builder (VASP / CIF)")
        self.geometry("1160x740")
        self.minsize(920, 600)
        self.on_select_structure = on_select_structure
        self.on_structures_changed = on_structures_changed

        bundled = available_poscar_files()
        initial_name = str(initial_filename) if initial_filename else (bundled[0] if bundled else "")
        self.structure_var = tk.StringVar(value=initial_name)
        self.h_var = tk.StringVar(value="0")
        self.k_var = tk.StringVar(value="0")
        self.l_var = tk.StringVar(value="1")
        self.status_var = tk.StringVar(value="Select a VASP or CIF structure to inspect or project.")

        self.current_path: Path | None = None
        self.current_structure: PoscarStructure | None = None
        self.current_projected: ProjectedStructure | None = None
        self.last_saved_projection_name: str | None = None
        self.is_modified = False
        self._last_synced_raw = ""
        self._synced_cell_lengths: tuple[float, float, float] = (0.0, 0.0, 0.0)
        self._synced_lattice = np.zeros((3, 3), dtype=float)

        self.cell_a_var = tk.StringVar()
        self.cell_b_var = tk.StringVar()
        self.cell_c_var = tk.StringVar()
        self.lattice_vars = [
            [tk.StringVar(), tk.StringVar(), tk.StringVar()] for _ in range(3)
        ]
        self.atom_row_vars: list[dict[str, tk.StringVar]] = []

        self._build_ui(bundled)
        if initial_name:
            self.load_structure(initial_name)

    def _build_ui(self, bundled: tuple[str, ...]) -> None:
        top_bar = ttk.Frame(self, padding=(10, 8))
        top_bar.pack(fill=tk.X)
        ttk.Label(top_bar, text="Structure file:").pack(side=tk.LEFT)
        self.file_combo = ttk.Combobox(
            top_bar,
            textvariable=self.structure_var,
            values=bundled,
            state="readonly" if bundled else "normal",
            width=34,
        )
        self.file_combo.pack(side=tk.LEFT, padx=(6, 6), fill=tk.X, expand=True)
        self.file_combo.bind("<<ComboboxSelected>>", lambda _e: self.load_structure(self.structure_var.get()))
        ttk.Button(top_bar, text="Browse VASP/CIF...", command=self._browse_external_vasp).pack(
            side=tk.LEFT, padx=(0, 6)
        )
        if self.on_select_structure is not None:
            self.use_layer_button = ttk.Button(
                top_bar,
                text="Use in layer",
                command=self._use_current_in_layer,
            )
            self.use_layer_button.pack(side=tk.LEFT)

        pane = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        pane.pack(fill=tk.BOTH, expand=True, padx=10, pady=(0, 6))

        left_frame = ttk.Frame(pane, padding=(0, 0, 6, 0))
        pane.add(left_frame, weight=1)
        self.left_notebook = ttk.Notebook(left_frame)
        self.left_notebook.pack(fill=tk.BOTH, expand=True)

        # Tab 1: Editable raw structure file viewer
        vasp_tab = ttk.Frame(self.left_notebook, padding=8)
        self.left_notebook.add(vasp_tab, text="Structure file")
        self.summary_label = ttk.Label(
            vasp_tab,
            text="",
            justify=tk.LEFT,
            anchor="nw",
        )
        self.summary_label.pack(fill=tk.X, pady=(0, 6))

        raw_frame = ttk.Frame(vasp_tab)
        raw_frame.pack(fill=tk.BOTH, expand=True)
        self.raw_text = tk.Text(
            raw_frame,
            wrap=tk.NONE,
            font=("TkFixedFont", 10),
            width=50,
            height=18,
            undo=True,
        )
        raw_y = ttk.Scrollbar(raw_frame, orient=tk.VERTICAL, command=self.raw_text.yview)
        raw_x = ttk.Scrollbar(raw_frame, orient=tk.HORIZONTAL, command=self.raw_text.xview)
        self.raw_text.configure(yscrollcommand=raw_y.set, xscrollcommand=raw_x.set)
        self.raw_text.grid(row=0, column=0, sticky="nsew")
        raw_y.grid(row=0, column=1, sticky="ns")
        raw_x.grid(row=1, column=0, sticky="ew")
        raw_frame.rowconfigure(0, weight=1)
        raw_frame.columnconfigure(0, weight=1)

        raw_actions = ttk.Frame(vasp_tab)
        raw_actions.pack(fill=tk.X, pady=(6, 0))
        ttk.Button(raw_actions, text="Apply text", command=self.apply_raw_text_edits).pack(
            side=tk.LEFT
        )
        ttk.Button(
            raw_actions,
            text="Save",
            command=lambda: self.save_current_structure(overwrite=True),
        ).pack(side=tk.LEFT, padx=(6, 0))
        ttk.Button(
            raw_actions,
            text="Save As...",
            command=lambda: self.save_current_structure(overwrite=False),
        ).pack(side=tk.LEFT, padx=(6, 0))
        ttk.Button(raw_actions, text="Revert", command=self.revert_edits).pack(
            side=tk.LEFT, padx=(6, 0)
        )
        if self.on_select_structure is not None:
            ttk.Button(
                raw_actions,
                text="Save & use in layer",
                command=lambda: self.save_current_structure(overwrite=True, use_in_layer=True),
            ).pack(side=tk.LEFT, padx=(6, 0))

        # Tab 2: Structured Cell & Atom Editor
        editor_tab = ttk.Frame(self.left_notebook, padding=8)
        self.left_notebook.add(editor_tab, text="Edit cell & atoms")

        lengths_frame = ttk.LabelFrame(editor_tab, text="Lattice lengths (Å)", padding=6)
        lengths_frame.pack(fill=tk.X, pady=(0, 6))
        for col_idx, (lbl, var) in enumerate(
            (("a:", self.cell_a_var), ("b:", self.cell_b_var), ("c:", self.cell_c_var))
        ):
            ttk.Label(lengths_frame, text=lbl).grid(row=0, column=col_idx * 2, sticky="w")
            entry = ttk.Entry(lengths_frame, textvariable=var, width=10)
            entry.grid(row=0, column=col_idx * 2 + 1, sticky="ew", padx=(2, 8))
            entry.bind("<Return>", lambda _e: self.apply_structured_edits())
            lengths_frame.columnconfigure(col_idx * 2 + 1, weight=1)

        vectors_frame = ttk.LabelFrame(editor_tab, text="Lattice vectors (a1, a2, a3 in Å)", padding=6)
        vectors_frame.pack(fill=tk.X, pady=(0, 6))
        for col_idx, axis_name in enumerate(("x", "y", "z"), start=1):
            ttk.Label(vectors_frame, text=axis_name).grid(row=0, column=col_idx, sticky="ew")
        for row_idx, vec_name in enumerate(("a1", "a2", "a3"), start=1):
            ttk.Label(vectors_frame, text=vec_name).grid(row=row_idx, column=0, sticky="w", padx=(0, 4))
            for col_idx in range(3):
                entry = ttk.Entry(
                    vectors_frame, textvariable=self.lattice_vars[row_idx - 1][col_idx], width=11
                )
                entry.grid(row=row_idx, column=col_idx + 1, sticky="ew", padx=2, pady=1)
                entry.bind("<Return>", lambda _e: self.apply_structured_edits())
                vectors_frame.columnconfigure(col_idx + 1, weight=1)

        atoms_box = ttk.LabelFrame(editor_tab, text="Atom fractional positions (u, v, w)", padding=6)
        atoms_box.pack(fill=tk.BOTH, expand=True, pady=(0, 6))
        atoms_header = ttk.Frame(atoms_box)
        atoms_header.pack(fill=tk.X, pady=(0, 4))
        ttk.Button(atoms_header, text="+ Add atom", command=self.add_atom_row).pack(side=tk.LEFT)
        ttk.Label(
            atoms_header,
            text="  Edit fractional coordinates and click Apply changes",
        ).pack(side=tk.LEFT)

        atoms_scroll_wrap = ttk.Frame(atoms_box)
        atoms_scroll_wrap.pack(fill=tk.BOTH, expand=True)
        self.atom_canvas = tk.Canvas(atoms_scroll_wrap, highlightthickness=0, height=180)
        atom_scroll = ttk.Scrollbar(atoms_scroll_wrap, orient=tk.VERTICAL, command=self.atom_canvas.yview)
        self.atom_canvas.configure(yscrollcommand=atom_scroll.set)
        self.atom_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        atom_scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.atom_editor_frame = ttk.Frame(self.atom_canvas)
        atom_window = self.atom_canvas.create_window((0, 0), window=self.atom_editor_frame, anchor="nw")
        self.atom_editor_frame.bind(
            "<Configure>",
            lambda _e: self.atom_canvas.configure(scrollregion=self.atom_canvas.bbox("all")),
        )
        self.atom_canvas.bind(
            "<Configure>",
            lambda event: self.atom_canvas.itemconfigure(atom_window, width=event.width),
        )

        editor_actions = ttk.Frame(editor_tab)
        editor_actions.pack(fill=tk.X)
        ttk.Button(editor_actions, text="Apply changes", command=self.apply_structured_edits).pack(
            side=tk.LEFT
        )
        ttk.Button(
            editor_actions,
            text="Save",
            command=lambda: self.save_current_structure(overwrite=True, from_structured=True),
        ).pack(side=tk.LEFT, padx=(6, 0))
        ttk.Button(
            editor_actions,
            text="Save As...",
            command=lambda: self.save_current_structure(overwrite=False, from_structured=True),
        ).pack(side=tk.LEFT, padx=(6, 0))
        if self.on_select_structure is not None:
            ttk.Button(
                editor_actions,
                text="Save & use in layer",
                command=lambda: self.save_current_structure(
                    overwrite=True, use_in_layer=True, from_structured=True
                ),
            ).pack(side=tk.LEFT, padx=(6, 0))

        # Tab 3: Visual Crystal Builder (hkl)
        builder_tab = ttk.Frame(self.left_notebook, padding=8)
        self.left_notebook.add(builder_tab, text="Crystal builder (hkl)")

        hkl_row = ttk.Frame(builder_tab)
        hkl_row.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(hkl_row, text="Miller indices (h k l):").pack(side=tk.LEFT)
        for label, var in (("h", self.h_var), ("k", self.k_var), ("l", self.l_var)):
            ttk.Label(hkl_row, text=f" {label}:").pack(side=tk.LEFT)
            ttk.Spinbox(hkl_row, from_=-12, to=12, textvariable=var, width=4).pack(
                side=tk.LEFT, padx=(2, 4)
            )
        ttk.Button(hkl_row, text="Update projection", command=self.update_projection).pack(
            side=tk.LEFT, padx=(6, 0)
        )

        preset_row = ttk.Frame(builder_tab)
        preset_row.pack(fill=tk.X, pady=(0, 8))
        ttk.Label(preset_row, text="Presets:").pack(side=tk.LEFT, padx=(0, 4))
        for h, k, l in ((0, 0, 1), (1, 1, 0), (1, 1, 1), (1, 0, 0), (0, 1, 0)):
            ttk.Button(
                preset_row,
                text=f"({h}{k}{l})",
                width=5,
                command=lambda hh=h, kk=k, ll=l: self._apply_preset(hh, kk, ll),
            ).pack(side=tk.LEFT, padx=2)

        self.projection_summary_label = ttk.Label(
            builder_tab,
            text="",
            justify=tk.LEFT,
            anchor="nw",
        )
        self.projection_summary_label.pack(fill=tk.X, pady=(0, 6))

        ttk.Label(builder_tab, text="Projected GenL POSCAR preview:").pack(anchor="w")
        proj_frame = ttk.Frame(builder_tab)
        proj_frame.pack(fill=tk.BOTH, expand=True, pady=(2, 6))
        self.projected_text = tk.Text(
            proj_frame,
            wrap=tk.NONE,
            font=("TkFixedFont", 10),
            width=50,
            height=14,
        )
        proj_y = ttk.Scrollbar(proj_frame, orient=tk.VERTICAL, command=self.projected_text.yview)
        proj_x = ttk.Scrollbar(proj_frame, orient=tk.HORIZONTAL, command=self.projected_text.xview)
        self.projected_text.configure(yscrollcommand=proj_y.set, xscrollcommand=proj_x.set)
        self.projected_text.grid(row=0, column=0, sticky="nsew")
        proj_y.grid(row=0, column=1, sticky="ns")
        proj_x.grid(row=1, column=0, sticky="ew")
        proj_frame.rowconfigure(0, weight=1)
        proj_frame.columnconfigure(0, weight=1)

        action_row = ttk.Frame(builder_tab)
        action_row.pack(fill=tk.X)
        ttk.Button(
            action_row,
            text="Save projected VASP...",
            command=self.save_projected_vasp,
        ).pack(side=tk.LEFT)
        ttk.Button(
            action_row,
            text="Save as CIF...",
            command=self.save_as_cif,
        ).pack(side=tk.LEFT, padx=(6, 0))
        if self.on_select_structure is not None:
            ttk.Button(
                action_row,
                text="Save & use in layer",
                command=lambda: self.save_projected_vasp(use_in_layer=True),
            ).pack(side=tk.LEFT, padx=(6, 0))

        # Right panel: 3D Crystal + 1D Projection plots
        right_frame = ttk.Frame(pane, padding=(6, 0, 0, 0))
        pane.add(right_frame, weight=2)
        self.figure = Figure(figsize=(6.4, 6.4), constrained_layout=True)
        self.crystal_axis = self.figure.add_subplot(211, projection="3d")
        self.projection_axis = self.figure.add_subplot(212)
        self.canvas = FigureCanvasTkAgg(self.figure, master=right_frame)
        self.toolbar = NavigationToolbar2Tk(self.canvas, right_frame, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side=tk.BOTTOM, fill=tk.X)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        ttk.Label(self, textvariable=self.status_var, padding=(10, 0, 10, 8)).pack(
            fill=tk.X
        )

    def _apply_preset(self, h: int, k: int, l: int) -> None:
        self.h_var.set(str(h))
        self.k_var.set(str(k))
        self.l_var.set(str(l))
        self.update_projection()

    def _browse_external_vasp(self) -> None:
        selected = filedialog.askopenfilename(
            parent=self,
            title="Choose VASP / POSCAR or CIF file",
            initialdir=str(STRUCTURE_DIR),
            filetypes=[
                ("Crystal structures", "*.vasp *.poscar POSCAR *.cif"),
                ("VASP / POSCAR", "*.vasp *.poscar POSCAR*"),
                ("CIF files", "*.cif"),
                ("All files", "*"),
            ],
        )
        if selected:
            self.load_structure(selected)

    def load_structure(self, filename: str | Path) -> None:
        path = resolve_poscar_path(filename)
        try:
            raw_content = path.read_text(encoding="utf-8")
            structure = read_poscar(path)
        except (OSError, ValueError) as exc:
            messagebox.showerror("Cannot read structure file", str(exc), parent=self)
            return

        self.current_path = path
        self.current_structure = structure
        self.last_saved_projection_name = None
        self.is_modified = False
        parent_resolved = path.parent.resolve()
        is_library = parent_resolved in {
            STRUCTURE_DIR.resolve(),
            USER_STRUCTURE_DIR.resolve(),
        }
        display_name = path.name if is_library else str(path)
        self.structure_var.set(display_name)

        self._set_raw_text(raw_content)
        self._sync_structured_editor(structure)
        self.summary_label.configure(text=format_poscar_summary(path, structure))

        self.update_projection()
        self.status_var.set(f"Loaded {path.name}")

    def _set_raw_text(self, content: str) -> None:
        self.raw_text.configure(state=tk.NORMAL)
        self.raw_text.delete("1.0", tk.END)
        self.raw_text.insert("1.0", content)
        self._last_synced_raw = self.raw_text.get("1.0", tk.END)

    def _sync_structured_editor(self, structure: PoscarStructure) -> None:
        a, b, c, _alpha, _beta, _gamma = _cell_parameters(structure)
        self._synced_cell_lengths = (a, b, c)
        self._synced_lattice = structure.lattice.copy()
        self.cell_a_var.set(f"{a:.8g}")
        self.cell_b_var.set(f"{b:.8g}")
        self.cell_c_var.set(f"{c:.8g}")
        for i in range(3):
            for j in range(3):
                self.lattice_vars[i][j].set(f"{self._synced_lattice[i, j]:.10g}")

        self.atom_row_vars.clear()
        for child in self.atom_editor_frame.winfo_children():
            child.destroy()

        for col_idx, header in enumerate(("#", "El", "u", "v", "w", "")):
            ttk.Label(self.atom_editor_frame, text=header).grid(
                row=0, column=col_idx, sticky="ew", padx=2
            )

        cursor = 0
        for element, count in zip(structure.types, structure.type_counts):
            for _ in range(int(count)):
                u, v, w = structure.positions[cursor]
                self._append_atom_row_widgets(element, float(u), float(v), float(w))
                cursor += 1
        for col_idx in (2, 3, 4):
            self.atom_editor_frame.columnconfigure(col_idx, weight=1)

    def _append_atom_row_widgets(self, element: str, u: float, v: float, w: float) -> None:
        row_vars = {
            "element": tk.StringVar(value=element),
            "u": tk.StringVar(value=f"{u:.8f}"),
            "v": tk.StringVar(value=f"{v:.8f}"),
            "w": tk.StringVar(value=f"{w:.8f}"),
        }
        self.atom_row_vars.append(row_vars)
        row_idx = len(self.atom_row_vars)
        ttk.Label(self.atom_editor_frame, text=str(row_idx), width=3).grid(
            row=row_idx, column=0, sticky="w", padx=2, pady=1
        )
        el_entry = ttk.Entry(self.atom_editor_frame, textvariable=row_vars["element"], width=4)
        el_entry.grid(row=row_idx, column=1, sticky="ew", padx=2, pady=1)
        for col_offset, key in enumerate(("u", "v", "w"), start=2):
            coord_entry = ttk.Entry(self.atom_editor_frame, textvariable=row_vars[key], width=11)
            coord_entry.grid(row=row_idx, column=col_offset, sticky="ew", padx=2, pady=1)
            coord_entry.bind("<Return>", lambda _e: self.apply_structured_edits())
        ttk.Button(
            self.atom_editor_frame,
            text="×",
            width=2,
            command=lambda target=row_vars: self._remove_atom_row(target),
        ).grid(row=row_idx, column=5, sticky="e", padx=2, pady=1)

    def add_atom_row(
        self,
        element: str | None = None,
        u: float = 0.0,
        v: float = 0.0,
        w: float = 0.0,
    ) -> None:
        default_el = element or (
            self.current_structure.types[0]
            if self.current_structure is not None and self.current_structure.types
            else "Fe"
        )
        self._append_atom_row_widgets(default_el, u, v, w)

    def _remove_atom_row(self, target_row: dict[str, tk.StringVar]) -> None:
        if len(self.atom_row_vars) <= 1:
            messagebox.showwarning(
                "Cannot remove atom",
                "A crystal structure must contain at least one atom.",
                parent=self,
            )
            return
        remaining = [
            (
                row["element"].get(),
                row["u"].get(),
                row["v"].get(),
                row["w"].get(),
            )
            for row in self.atom_row_vars
            if row is not target_row
        ]
        self.atom_row_vars.clear()
        for child in self.atom_editor_frame.winfo_children():
            child.destroy()
        for col_idx, header in enumerate(("#", "El", "u", "v", "w", "")):
            ttk.Label(self.atom_editor_frame, text=header).grid(
                row=0, column=col_idx, sticky="ew", padx=2
            )
        for el, u_txt, v_txt, w_txt in remaining:
            try:
                u_val, v_val, w_val = float(u_txt), float(v_txt), float(w_txt)
            except ValueError:
                u_val = v_val = w_val = 0.0
            self._append_atom_row_widgets(el, u_val, v_val, w_val)

    def _update_after_structure_edit(
        self,
        structure: PoscarStructure,
        *,
        raw_text_content: str | None = None,
        status_message: str = "Applied structure edits",
    ) -> None:
        self.current_structure = structure
        self.last_saved_projection_name = None
        self.is_modified = True
        if raw_text_content is None:
            is_cif = self.current_path is not None and self.current_path.suffix.lower() == ".cif"
            if is_cif:
                title = self.current_path.stem if self.current_path is not None else "GenL"
                raw_text_content = format_cif_text(structure, title=title)
            else:
                comment = self.current_path.stem if self.current_path is not None else "GenL structure"
                raw_text_content = format_poscar_text(structure, comment=comment)
        self._set_raw_text(raw_text_content)
        self._sync_structured_editor(structure)
        summary_path = self.current_path or Path("unsaved.vasp")
        self.summary_label.configure(text=format_poscar_summary(summary_path, structure))
        self.update_projection()
        self.status_var.set(status_message)

    def apply_raw_text_edits(self) -> PoscarStructure | None:
        text = self.raw_text.get("1.0", tk.END)
        stripped = text.strip()
        if not stripped:
            messagebox.showerror("Invalid structure text", "Structure text is empty.", parent=self)
            return None
        try:
            is_cif = (
                (self.current_path is not None and self.current_path.suffix.lower() == ".cif")
                or stripped.lower().startswith("data_")
                or "_cell_length_a" in stripped.lower()
            )
            source = str(self.current_path) if self.current_path is not None else "<edited>"
            structure = parse_cif_text(text, source) if is_cif else parse_poscar_text(text, source)
        except ValueError as exc:
            messagebox.showerror("Invalid structure text", str(exc), parent=self)
            return None
        self._update_after_structure_edit(
            structure,
            raw_text_content=text.rstrip("\n") + "\n",
            status_message="Applied edits from structure text (unsaved)",
        )
        return structure

    def apply_structured_edits(self) -> PoscarStructure | None:
        try:
            lattice = np.zeros((3, 3), dtype=float)
            for i in range(3):
                for j in range(3):
                    val = float(self.lattice_vars[i][j].get().strip())
                    if not np.isfinite(val):
                        raise ValueError("Lattice vector components must be finite numbers")
                    lattice[i, j] = val

            length_inputs = [
                float(self.cell_a_var.get().strip()),
                float(self.cell_b_var.get().strip()),
                float(self.cell_c_var.get().strip()),
            ]
            for idx, (new_len, old_len) in enumerate(zip(length_inputs, self._synced_cell_lengths)):
                if not np.isfinite(new_len) or new_len <= 0.0:
                    raise ValueError("Lattice lengths a, b, c must be positive")
                row_unchanged = np.allclose(lattice[idx], self._synced_lattice[idx], rtol=1e-9, atol=1e-9)
                len_changed = abs(new_len - old_len) > 1e-8
                if len_changed and row_unchanged:
                    norm = float(np.linalg.norm(lattice[idx]))
                    if norm <= 0.0:
                        raise ValueError("Cannot scale a zero-length lattice vector")
                    lattice[idx] = lattice[idx] * (new_len / norm)

            if abs(float(np.linalg.det(lattice))) <= 1e-9:
                raise ValueError("Lattice vectors have zero unit-cell volume")

            if not self.atom_row_vars:
                raise ValueError("Structure must contain at least one atom")

            grouped: dict[str, list[list[float]]] = {}
            valid_symbols = set(ELEMENT_SYMBOLS)
            for idx, row in enumerate(self.atom_row_vars, start=1):
                el = row["element"].get().strip()
                if el not in valid_symbols:
                    raise ValueError(f"Atom {idx}: unknown element symbol {el!r}")
                u = float(row["u"].get().strip())
                v = float(row["v"].get().strip())
                w = float(row["w"].get().strip())
                if not (np.isfinite(u) and np.isfinite(v) and np.isfinite(w)):
                    raise ValueError(f"Atom {idx}: fractional coordinates must be finite")
                grouped.setdefault(el, []).append([u, v, w])

            types = tuple(grouped.keys())
            type_counts = np.array([len(grouped[el]) for el in types], dtype=int)
            positions = np.vstack([np.asarray(grouped[el], dtype=float) for el in types])
            structure = PoscarStructure(
                types,
                type_counts,
                positions,
                lattice[0],
                lattice[1],
                lattice[2],
            )
        except ValueError as exc:
            messagebox.showerror("Invalid crystal parameters", str(exc), parent=self)
            return None

        self._update_after_structure_edit(
            structure,
            raw_text_content=None,
            status_message="Applied cell & atom edits (unsaved)",
        )
        return structure

    def revert_edits(self) -> None:
        if self.current_path is not None and self.current_path.is_file():
            self.load_structure(self.current_path)
            self.status_var.set(f"Reverted changes from {self.current_path.name}")

    def save_current_structure(
        self,
        output_path: str | Path | None = None,
        *,
        overwrite: bool = False,
        use_in_layer: bool = False,
        from_structured: bool = False,
    ) -> Path | None:
        if from_structured:
            if self.apply_structured_edits() is None:
                return None
        elif self.raw_text.get("1.0", tk.END) != self._last_synced_raw:
            if self.apply_raw_text_edits() is None:
                return None
        elif self.current_structure is None:
            return None

        assert self.current_structure is not None
        if output_path is not None:
            target = Path(output_path)
        elif overwrite and self.current_path is not None and os.access(self.current_path.parent, os.W_OK):
            target = self.current_path
        else:
            stem = self.current_path.stem if self.current_path is not None else "crystal"
            default_ext = ".cif" if (self.current_path is not None and self.current_path.suffix.lower() == ".cif") else ".vasp"
            selected = filedialog.asksaveasfilename(
                parent=self,
                title="Save crystal structure",
                initialdir=str(writable_structure_save_dir()),
                initialfile=f"{stem}{default_ext}",
                defaultextension=default_ext,
                filetypes=[
                    ("VASP structure", "*.vasp"),
                    ("CIF crystal structure", "*.cif"),
                    ("All files", "*"),
                ],
            )
            if not selected:
                return None
            target = Path(selected)

        if target.suffix.lower() == ".cif":
            written = write_cif(self.current_structure, target, title=target.stem)
        else:
            written = write_poscar(self.current_structure, target, comment=target.stem)

        self.current_path = written
        self.is_modified = False
        self._set_raw_text(written.read_text(encoding="utf-8"))
        self.summary_label.configure(text=format_poscar_summary(written, self.current_structure))

        bundled = available_poscar_files()
        self.file_combo.configure(
            values=bundled,
            state="readonly" if bundled else "normal",
        )
        parent_resolved = written.resolve().parent
        saved_choice = (
            written.name
            if parent_resolved in {STRUCTURE_DIR.resolve(), USER_STRUCTURE_DIR.resolve()}
            else str(written.resolve())
        )
        self.structure_var.set(saved_choice)
        if self.on_structures_changed is not None:
            self.on_structures_changed()
        self.status_var.set(f"Saved structure: {written.name}")

        if use_in_layer and self.on_select_structure is not None:
            self.on_select_structure(saved_choice, None)
            self.destroy()
        return written

    def _parse_hkl(self) -> tuple[int, int, int]:
        try:
            h = int(self.h_var.get().strip())
            k = int(self.k_var.get().strip())
            l = int(self.l_var.get().strip())
        except ValueError as exc:
            raise ValueError("Miller indices (h, k, l) must be integers") from exc
        if (h, k, l) == (0, 0, 0):
            raise ValueError("Miller indices cannot all be zero")
        return (h, k, l)

    def update_projection(self) -> None:
        if self.current_structure is None:
            return
        try:
            hkl = self._parse_hkl()
            projected = project_structure(self.current_structure, hkl)
        except ValueError as exc:
            messagebox.showerror("Invalid projection", str(exc), parent=self)
            return

        self.current_projected = projected
        levels, counts = np.unique(
            np.round(projected.z / projected.period, 6),
            return_counts=True,
        )
        level_summary = ", ".join(
            f"{lvl:.4f} ({cnt})" for lvl, cnt in zip(levels, counts)
        )
        self.projection_summary_label.configure(
            text=(
                f"Reduced (h k l): ({projected.hkl[0]} {projected.hkl[1]} {projected.hkl[2]})\n"
                f"d_hkl = {projected.period:.5f} Å,  A_eff = V / d_hkl = {projected.area:.5f} Å²\n"
                f"Atomic levels z/d (count): {level_summary}"
            )
        )
        preview = build_projection_poscar_text(projected)
        self.projected_text.configure(state=tk.NORMAL)
        self.projected_text.delete("1.0", tk.END)
        self.projected_text.insert("1.0", preview)
        self.projected_text.configure(state=tk.DISABLED)

        self._draw_plots(self.current_structure, projected)
        self.status_var.set(
            f"Projected {self.current_path.name if self.current_path else 'structure'} "
            f"onto ({projected.hkl[0]} {projected.hkl[1]} {projected.hkl[2]}): "
            f"d_hkl = {projected.period:.4f} Å"
        )

    def _draw_plots(self, structure: PoscarStructure, projected: ProjectedStructure) -> None:
        ax3 = self.crystal_axis
        ax3.clear()
        lattice = structure.lattice
        a1, a2, a3 = structure.a1, structure.a2, structure.a3

        # Unit cell wireframe
        corners = np.array(
            [[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)],
            dtype=float,
        )
        cart_corners = corners @ lattice
        for i0 in range(8):
            for i1 in range(i0 + 1, 8):
                if int(np.sum(np.abs(corners[i0] - corners[i1]))) == 1:
                    ax3.plot(
                        [cart_corners[i0, 0], cart_corners[i1, 0]],
                        [cart_corners[i0, 1], cart_corners[i1, 1]],
                        [cart_corners[i0, 2], cart_corners[i1, 2]],
                        color="#9CA3AF",
                        linewidth=0.9,
                        linestyle="--",
                    )

        # Lattice basis arrows
        origin = np.zeros(3)
        for vec, label, color in (
            (a1, "a1", "#DC2626"),
            (a2, "a2", "#16A34A"),
            (a3, "a3", "#2563EB"),
        ):
            ax3.quiver(
                origin[0], origin[1], origin[2],
                vec[0], vec[1], vec[2],
                color=color,
                linewidth=1.6,
                arrow_length_ratio=0.12,
            )
            tip = vec * 1.06
            ax3.text(tip[0], tip[1], tip[2], label, color=color, fontsize=9)

        # Atoms colored by species
        cart_atoms = np.mod(structure.positions, 1.0) @ lattice
        cursor = 0
        species_colors: dict[str, str] = {}
        for idx, (symbol, count) in enumerate(zip(structure.types, structure.type_counts)):
            color = _ELEMENT_COLORS[idx % len(_ELEMENT_COLORS)]
            species_colors[symbol] = color
            pts = cart_atoms[cursor : cursor + int(count)]
            cursor += int(count)
            if pts.size:
                ax3.scatter(
                    pts[:, 0],
                    pts[:, 1],
                    pts[:, 2],
                    color=color,
                    s=70,
                    edgecolors="#111827",
                    linewidths=0.6,
                    label=f"{symbol} ({int(count)})",
                )

        # Highlighted (hkl) plane & normal vector
        vertices = _plane_polygon_vertices(lattice, projected.hkl, phase_offset=0.5)
        if vertices is None:
            vertices = _plane_polygon_vertices(lattice, projected.hkl, phase_offset=0.0)
        if vertices is not None:
            poly = Poly3DCollection(
                [vertices],
                alpha=0.22,
                facecolor="#0F766E",
                edgecolor="#0F766E",
                linewidths=1.2,
            )
            ax3.add_collection3d(poly)

        reciprocal = 2.0 * np.pi * np.linalg.inv(lattice).T
        g_vec = np.asarray(projected.hkl, dtype=float) @ reciprocal
        g_hat = g_vec / np.linalg.norm(g_vec)
        cell_center = 0.5 * (a1 + a2 + a3)
        normal_len = 0.5 * max(
            float(np.linalg.norm(a1)),
            float(np.linalg.norm(a2)),
            float(np.linalg.norm(a3)),
        )
        ax3.quiver(
            cell_center[0], cell_center[1], cell_center[2],
            g_hat[0] * normal_len, g_hat[1] * normal_len, g_hat[2] * normal_len,
            color="#0F766E",
            linewidth=2.0,
            arrow_length_ratio=0.18,
        )
        ax3.text(
            cell_center[0] + g_hat[0] * normal_len * 1.1,
            cell_center[1] + g_hat[1] * normal_len * 1.1,
            cell_center[2] + g_hat[2] * normal_len * 1.1,
            f"({projected.hkl[0]}{projected.hkl[1]}{projected.hkl[2]})",
            color="#0F766E",
            fontsize=9,
            fontweight="bold",
        )
        ax3.set_xlabel("x (Å)")
        ax3.set_ylabel("y (Å)")
        ax3.set_zlabel("z (Å)")
        ax3.set_title(
            f"3D unit cell & ({projected.hkl[0]} {projected.hkl[1]} {projected.hkl[2]}) plane"
        )
        ax3.legend(loc="upper left", fontsize=8)
        ax3.set_box_aspect((1.0, 1.0, 1.0))

        # 1D Specular projection across 2 periods
        ax1 = self.projection_axis
        ax1.clear()
        period = projected.period
        cursor = 0
        for idx, (symbol, count) in enumerate(zip(structure.types, structure.type_counts)):
            color = species_colors.get(symbol, _ELEMENT_COLORS[idx % len(_ELEMENT_COLORS)])
            z_species = projected.z[cursor : cursor + int(count)]
            cursor += int(count)
            z_two_periods = np.concatenate((z_species, z_species + period))
            y_positions = np.full_like(z_two_periods, idx + 1, dtype=float)
            ax1.scatter(
                z_two_periods,
                y_positions,
                color=color,
                s=65,
                edgecolors="#111827",
                linewidths=0.6,
                zorder=3,
                label=symbol,
            )
            for z_val in np.unique(np.round(z_two_periods, 6)):
                ax1.axvline(z_val, color=color, alpha=0.35, linewidth=1.0, zorder=1)

        ax1.axvline(period, color="#1F2933", linestyle="--", linewidth=1.1, zorder=2)
        ax1.text(
            period,
            0.96,
            f" d_hkl = {period:.4f} Å",
            transform=ax1.get_xaxis_transform(),
            va="top",
            ha="left",
            fontsize=8,
            color="#1F2933",
        )
        ax1.set_xlim(-0.08 * period, 2.08 * period)
        ax1.set_ylim(0.4, max(1.6, len(structure.types) + 0.6))
        ax1.set_yticks(range(1, len(structure.types) + 1))
        ax1.set_yticklabels(list(structure.types))
        ax1.set_xlabel("Projected coordinate z along normal (Å)")
        ax1.set_ylabel("Species")
        ax1.tick_params(which="both", top=True, right=True, direction="in")
        ax1.grid(True, alpha=0.35)
        ax1.legend(loc="upper right", fontsize=8)

        self.canvas.draw()
        self.toolbar.update()

    def save_as_cif(self, output_path: str | Path | None = None) -> Path | None:
        if self.current_structure is None:
            return None
        if output_path is None:
            stem = self.current_path.stem if self.current_path is not None else "crystal"
            selected = filedialog.asksaveasfilename(
                parent=self,
                title="Save structure as CIF",
                initialdir=str(writable_structure_save_dir()),
                initialfile=f"{stem}.cif",
                defaultextension=".cif",
                filetypes=[("CIF crystal structure", "*.cif"), ("All files", "*")],
            )
            if not selected:
                return None
            target = Path(selected)
        else:
            target = Path(output_path)

        title = self.current_path.stem if self.current_path is not None else "GenL"
        written = write_cif(self.current_structure, target, title=title)
        bundled = available_poscar_files()
        self.file_combo.configure(
            values=bundled,
            state="readonly" if bundled else "normal",
        )
        if self.on_structures_changed is not None:
            self.on_structures_changed()
        self.status_var.set(f"Saved CIF structure: {written.name}")
        return written

    def save_projected_vasp(
        self,
        output_path: str | Path | None = None,
        *,
        use_in_layer: bool = False,
    ) -> Path | None:
        if self.current_projected is None:
            self.update_projection()
        if self.current_projected is None:
            return None

        if output_path is None:
            stem = self.current_path.stem if self.current_path is not None else "crystal"
            h, k, l = self.current_projected.hkl
            suggested = f"{stem}_{h}{k}{l}_projected.vasp"
            selected = filedialog.asksaveasfilename(
                parent=self,
                title="Save projected VASP file",
                initialdir=str(writable_structure_save_dir()),
                initialfile=suggested,
                defaultextension=".vasp",
                filetypes=[("VASP structure", "*.vasp"), ("All files", "*")],
            )
            if not selected:
                return None
            target = Path(selected)
        else:
            target = Path(output_path)

        written = write_genl_projection(self.current_projected, target)
        bundled = available_poscar_files()
        self.file_combo.configure(
            values=bundled,
            state="readonly" if bundled else "normal",
        )
        if self.on_structures_changed is not None:
            self.on_structures_changed()
        written_parent = written.resolve().parent
        saved_choice = (
            written.name
            if written_parent in {STRUCTURE_DIR.resolve(), USER_STRUCTURE_DIR.resolve()}
            else str(written.resolve())
        )
        self.last_saved_projection_name = saved_choice
        self.status_var.set(f"Saved projected structure: {written.name}")

        if use_in_layer and self.on_select_structure is not None:
            self.on_select_structure(saved_choice, 3)
            self.destroy()
        return written

    def _use_current_in_layer(self) -> None:
        if self.on_select_structure is None or self.current_path is None:
            return
        if self.last_saved_projection_name is not None:
            self.on_select_structure(self.last_saved_projection_name, 3)
            self.destroy()
            return
        if self.is_modified or self.raw_text.get("1.0", tk.END) != self._last_synced_raw:
            self.save_current_structure(overwrite=True, use_in_layer=True)
            return
        parent_resolved = self.current_path.resolve().parent
        choice = (
            self.current_path.name
            if parent_resolved in {STRUCTURE_DIR.resolve(), USER_STRUCTURE_DIR.resolve()}
            else str(self.current_path.resolve())
        )
        self.on_select_structure(choice, None)
        self.destroy()
