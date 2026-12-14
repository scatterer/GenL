from pathlib import Path
import tempfile

import numpy as np

from genl.crystal import project_structure, write_genl_projection
from genl.poscar import PoscarStructure, read_poscar
from genl.paths import STRUCTURE_DIR


def test_cartesian_selective_poscar_is_normalized_to_fractional():
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "POSCAR"
        path.write_text(
            "X\n2.0\n1 0 0\n0 1 0\n0 0 1\nSi\n1\n"
            "Selective dynamics\nCartesian\n"
            "0.5 1.0 1.5 T F T\n",
            encoding="utf-8",
        )
        structure = read_poscar(path)
        np.testing.assert_allclose(structure.lattice, np.eye(3) * 2.0)
        np.testing.assert_allclose(structure.positions[0], [0.5, 1.0, 1.5])


def test_si_111_projection_matches_known_bilayer():
    conventional = read_poscar("Si_fractional.vasp", STRUCTURE_DIR)
    projected = project_structure(conventional, (1, 1, 1))

    d111 = 5.431 / np.sqrt(3.0)
    assert np.isclose(projected.period, d111)

    levels, counts = np.unique(
        np.round(projected.z / projected.period, 10),
        return_counts=True,
    )
    np.testing.assert_allclose(levels, [0.0, 0.75])
    np.testing.assert_array_equal(counts, [4, 4])

    oriented = read_poscar("si_111_fractional.vasp", STRUCTURE_DIR)
    oriented_z = np.mod(oriented.positions[:, 2] * 3.0, 1.0)
    oriented_levels = np.unique(np.round(oriented_z, 6))
    np.testing.assert_allclose(oriented_levels, [0.0, 0.75], atol=2e-6)


def test_projection_is_representation_invariant():
    structure = read_poscar("Si_fractional.vasp", STRUCTURE_DIR)
    projected = project_structure(structure, (1, 1, 1))

    # 2x2x1 supercell: four times the atoms, four times the volume,
    # and covariant Miller indices (2, 2, 1) for the same physical (1, 1, 1) planes.
    super_positions = np.vstack(
        [
            (structure.positions + np.array([ix, iy, 0.0])) / np.array([2.0, 2.0, 1.0])
            for ix in range(2)
            for iy in range(2)
        ]
    )
    supercell = PoscarStructure(
        structure.types,
        structure.type_counts * 4,
        super_positions,
        structure.a1 * 2.0,
        structure.a2 * 2.0,
        structure.a3,
    )
    projected_super = project_structure(supercell, (2, 2, 1))

    assert np.isclose(projected_super.period, projected.period)
    assert np.isclose(projected_super.area, 4.0 * projected.area)
    assert np.isclose(
        len(projected_super.z) / projected_super.area,
        len(projected.z) / projected.area,
    )

    # Primitive diamond cell (2 atoms, 1/4 volume): same (1, 1, 1) period and areal density.
    a = 5.431
    primitive = PoscarStructure(
        ("Si",),
        np.array([2]),
        np.array([[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]]),
        np.array([0.0, 0.5 * a, 0.5 * a]),
        np.array([0.5 * a, 0.0, 0.5 * a]),
        np.array([0.5 * a, 0.5 * a, 0.0]),
    )
    projected_prim = project_structure(primitive, (1, 1, 1))
    assert np.isclose(projected_prim.period, projected.period)
    assert np.isclose(projected_prim.area, projected.area / 4.0)
    assert np.isclose(
        len(projected_prim.z) / projected_prim.area,
        len(projected.z) / projected.area,
    )


def test_projection_writer_round_trips_genl_geometry():
    structure = PoscarStructure(
        ("X",),
        np.array([1]),
        np.array([[0.0, 0.0, 0.0]]),
        *np.eye(3) * 3.0,
    )
    projected = project_structure(structure, (1, 1, 1))

    with tempfile.TemporaryDirectory() as directory:
        path = write_genl_projection(
            projected,
            Path(directory) / "projected.vasp",
        )
        reread = read_poscar(path)
        assert np.isclose(np.linalg.norm(reread.a3), projected.period)
        assert np.isclose(
            np.linalg.norm(np.cross(reread.a1, reread.a2)),
            projected.area,
        )


def test_si_111_projection_reproduces_si_111_scattering_and_density():
    import dataclasses

    from genl import Control, Instrument, Layer, calc_dynamic_density, calc_kinematic
    from genl.paths import FORM_FACTOR_DIR

    conventional = read_poscar("Si_fractional.vasp", STRUCTURE_DIR)
    ref = read_poscar("si_111_fractional.vasp", STRUCTURE_DIR)
    scale = (np.linalg.norm(ref.a3) / np.sqrt(3.0)) / np.linalg.norm(conventional.a1)
    conventional_matched = dataclasses.replace(
        conventional,
        a1=conventional.a1 * scale,
        a2=conventional.a2 * scale,
        a3=conventional.a3 * scale,
    )
    projected = project_structure(conventional_matched, (1, 1, 1))
    wavelength = 1.5406
    twotheta = np.linspace(26.0, 31.0, 101)
    q = 4.0 * np.pi / wavelength * np.sin(np.deg2rad(twotheta / 2.0))
    ctrl_dyn = Control(pol=2, model="density")
    ctrl_kin = Control(pol=2, model="kinematic")
    inst = Instrument(theta_m=2.0, theta=twotheta / 2.0)

    with tempfile.TemporaryDirectory() as directory:
        proj_path = write_genl_projection(projected, Path(directory) / "Si_111_proj.vasp")

        stack_proj = [
            Layer(direction=1, n=1e6, filename="MgO_001_fractional.vasp"),
            Layer(direction=3, n=30, filename=proj_path, dinterface=2.0),
        ]
        stack_ref = [
            Layer(direction=1, n=1e6, filename="MgO_001_fractional.vasp"),
            Layer(direction=3, n=10, filename="si_111_fractional.vasp", dinterface=2.0),
        ]
        dyn_proj = calc_dynamic_density(
            q, wavelength, stack_proj, ctrl_dyn, inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, slices=50,
        )
        dyn_ref = calc_dynamic_density(
            q, wavelength, stack_ref, ctrl_dyn, inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, slices=50,
        )
        np.testing.assert_allclose(dyn_proj.refl, dyn_ref.refl, rtol=1e-4, atol=1e-9)
        np.testing.assert_allclose(dyn_proj.rho_e, dyn_ref.rho_e, rtol=1e-3, atol=1e-4)

        kin_proj = calc_kinematic(
            q, wavelength, stack_proj, ctrl_kin, inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, absorption=True,
        )
        kin_ref = calc_kinematic(
            q, wavelength, stack_ref, ctrl_kin, inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, absorption=True,
        )
        np.testing.assert_allclose(kin_proj.refl, kin_ref.refl, rtol=1e-4, atol=1e-9)


def test_fe_projected_planes_simulate_cleanly():
    from genl import Control, Instrument, Layer, calc_dynamic_density, calc_kinematic
    from genl.paths import FORM_FACTOR_DIR

    fe = read_poscar("Fe_fractional.vasp", STRUCTURE_DIR)
    wavelength = 1.5406
    twotheta = np.linspace(40.0, 70.0, 121)
    q = 4.0 * np.pi / wavelength * np.sin(np.deg2rad(twotheta / 2.0))
    with tempfile.TemporaryDirectory() as directory:
        for hkl in ((1, 1, 0), (0, 0, 1)):
            proj = project_structure(fe, hkl)
            path = write_genl_projection(proj, Path(directory) / f"Fe_{hkl[0]}{hkl[1]}{hkl[2]}.vasp")
            stack = [
                Layer(direction=1, n=1e6, filename="MgO_001_fractional.vasp"),
                Layer(direction=3, n=20, filename=path, dinterface=1.5),
            ]
            dyn = calc_dynamic_density(
                q, wavelength, stack, Control(pol=2, model="density"), Instrument(theta_m=2.0),
                poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, slices=50,
            )
            kin = calc_kinematic(
                q, wavelength, stack, Control(pol=2, model="kinematic"),
                Instrument(theta_m=2.0, theta=twotheta / 2.0),
                poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, absorption=True,
            )
            assert np.all(np.isfinite(dyn.refl))
            assert np.all(np.isfinite(kin.refl))
            assert np.max(dyn.refl) > 0.0
            assert np.max(kin.refl) > 0.0


def test_visual_crystal_builder_dialog_views_projects_and_saves():
    import tkinter as tk
    from genl.crystal_viewer import VaspCrystalDialog

    root = tk.Tk()
    root.withdraw()
    selected_calls = []
    try:
        dialog = VaspCrystalDialog(
            root,
            initial_filename="Fe_fractional.vasp",
            on_select_structure=lambda name, direction: selected_calls.append((name, direction)),
        )
        root.update()
        raw = dialog.raw_text.get("1.0", tk.END)
        assert "Fe" in raw
        assert "Direct" in raw

        dialog.load_structure("Si_fractional.vasp")
        dialog.h_var.set("1")
        dialog.k_var.set("1")
        dialog.l_var.set("1")
        dialog.update_projection()
        root.update()

        summary = dialog.projection_summary_label.cget("text")
        assert "(1 1 1)" in summary
        assert "3.135" in summary
        assert "GenL projection (1 1 1)" in dialog.projected_text.get("1.0", tk.END)

        with tempfile.TemporaryDirectory() as directory:
            out_path = Path(directory) / "Si_111_from_builder.vasp"
            written = dialog.save_projected_vasp(output_path=out_path, use_in_layer=True)
            assert written == out_path
            assert out_path.is_file()
            reread = read_poscar(out_path)
            assert np.isclose(np.linalg.norm(reread.a3), 5.431 / np.sqrt(3.0))
        assert len(selected_calls) == 1
        assert selected_calls[0][1] == 3
    finally:
        root.destroy()


def test_parse_and_format_poscar_round_trip():
    from genl.poscar import format_poscar_text, parse_poscar_text, write_poscar

    original = read_poscar("Fe_fractional.vasp", STRUCTURE_DIR)
    text = format_poscar_text(original, comment="Fe edited")
    parsed = parse_poscar_text(text)
    assert parsed.types == original.types
    np.testing.assert_array_equal(parsed.type_counts, original.type_counts)
    np.testing.assert_allclose(parsed.lattice, original.lattice, atol=1e-7)
    np.testing.assert_allclose(parsed.positions, original.positions, atol=1e-7)

    with tempfile.TemporaryDirectory() as directory:
        out_path = Path(directory) / "Fe_written.vasp"
        write_poscar(original, out_path, comment="Fe written")
        reread = read_poscar(out_path)
        np.testing.assert_allclose(reread.lattice, original.lattice, atol=1e-7)
        np.testing.assert_allclose(reread.positions, original.positions, atol=1e-7)


def test_vasp_viewer_structured_and_raw_editing_and_save():
    import tkinter as tk
    from genl.crystal_viewer import VaspCrystalDialog

    root = tk.Tk()
    root.withdraw()
    selected_calls = []
    try:
        dialog = VaspCrystalDialog(
            root,
            initial_filename="Fe_fractional.vasp",
            on_select_structure=lambda name, direction: selected_calls.append((name, direction)),
        )
        root.update()

        # Structured edit: change c lattice length and atom 2 fractional w coordinate.
        dialog.cell_c_var.set("3.10")
        dialog.atom_row_vars[1]["w"].set("0.48")
        updated = dialog.apply_structured_edits()
        assert updated is not None
        assert dialog.is_modified is True
        assert np.isclose(np.linalg.norm(dialog.current_structure.a3), 3.10, atol=1e-6)
        assert np.isclose(dialog.current_structure.positions[1, 2], 0.48, atol=1e-6)
        assert np.isclose(dialog.current_projected.period, 3.10, atol=1e-5)
        assert "3.1000000000" in dialog.raw_text.get("1.0", tk.END)

        # Raw-text edit: replace 3.1000000000 -> 3.0500000000 and apply back to structured editor.
        raw_content = dialog.raw_text.get("1.0", tk.END).replace("3.1000000000", "3.0500000000")
        dialog.raw_text.delete("1.0", tk.END)
        dialog.raw_text.insert("1.0", raw_content)
        reparsed = dialog.apply_raw_text_edits()
        assert reparsed is not None
        assert np.isclose(float(dialog.cell_c_var.get()), 3.05, atol=1e-5)

        with tempfile.TemporaryDirectory() as directory:
            out_path = Path(directory) / "Fe_edited.vasp"
            saved = dialog.save_current_structure(output_path=out_path, use_in_layer=True)
            assert saved == out_path
            assert out_path.is_file()
            reread = read_poscar(out_path)
            assert np.isclose(np.linalg.norm(reread.a3), 3.05, atol=1e-6)
            assert np.isclose(reread.positions[1, 2], 0.48, atol=1e-6)
        assert len(selected_calls) == 1
        assert selected_calls[0][1] is None
    finally:
        root.destroy()


def test_dynamic_workspace_invalidates_when_vasp_file_changes_on_disk():
    import dataclasses
    import os
    from genl import Control, DynamicWorkspace, Instrument, Layer, calc_dynamic_density
    from genl.paths import FORM_FACTOR_DIR
    from genl.poscar import write_poscar

    q = np.linspace(4.1, 4.6, 41)
    wavelength = 1.5406
    inst = Instrument(theta_m=2.0, theta=np.rad2deg(np.arcsin(q * wavelength / (4.0 * np.pi))))
    ws = DynamicWorkspace()
    orig = read_poscar("Fe_fractional.vasp", STRUCTURE_DIR)

    with tempfile.TemporaryDirectory() as directory:
        vasp_path = Path(directory) / "Fe_temp.vasp"
        write_poscar(orig, vasp_path)
        stack = [Layer(1, 1e6, "MgO_001_fractional.vasp"), Layer(3, 12, vasp_path)]
        res1 = calc_dynamic_density(
            q, wavelength, stack, Control(pol=2), inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, workspace=ws,
        )

        strained = dataclasses.replace(orig, a3=orig.a3 * 1.08)
        write_poscar(strained, vasp_path)
        stat = vasp_path.stat()
        os.utime(vasp_path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))
        res2 = calc_dynamic_density(
            q, wavelength, stack, Control(pol=2), inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, workspace=ws,
        )
        assert not np.allclose(res1.refl, res2.refl)

