from __future__ import annotations

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import tkinter as tk
import unittest
import zipfile

import numpy as np

from genl import (
    Control,
    DynamicWorkspace,
    Instrument,
    Layer,
    calc_dynamic_density,
    calc_kinematic,
    debye_waller_from_debye_temp,
    debye_waller_info,
    debye_waller_prefactor,
    project_structure,
    read_cif,
    read_poscar,
    read_structure,
    write_cif,
)
from genl.crystal_viewer import VaspCrystalDialog
from genl.debye import _MATLAB_DEBYE_WALLER_B
from genl.paths import FORM_FACTOR_DIR, REPOSITORY_ROOT, STRUCTURE_DIR


class DebyeWallerTests(unittest.TestCase):
    def test_all_92_elements_have_positive_full_table_and_preserve_matlab_table(self):
        for z, legacy_b in _MATLAB_DEBYE_WALLER_B.items():
            self.assertAlmostEqual(
                debye_waller_prefactor(z, temperature=293.0, table="matlab"),
                legacy_b,
                places=12,
            )
            self.assertAlmostEqual(
                debye_waller_prefactor(z, temperature=293.0, table="full"),
                legacy_b,
                places=12,
            )

        for z in range(1, 93):
            b_293 = debye_waller_prefactor(z, temperature=293.0, table="full")
            self.assertGreater(b_293, 0.0, msg=f"Missing full Debye-Waller value for Z={z}")

        for missing_in_legacy in ("O", "Mg", "Ga", "As", "Co", "Ti", "Sr", "U"):
            self.assertGreater(debye_waller_prefactor(missing_in_legacy, table="full"), 0.0)
            self.assertEqual(debye_waller_prefactor(missing_in_legacy, table="matlab"), 0.0)

    def test_temperature_monotonicity_zero_point_and_info(self):
        b0 = debye_waller_prefactor("Fe", temperature=0.0)
        b100 = debye_waller_prefactor("Fe", temperature=100.0)
        b293 = debye_waller_prefactor("Fe", temperature=293.0)
        b600 = debye_waller_prefactor("Fe", temperature=600.0)
        self.assertGreater(b0, 0.0)
        self.assertLess(b0, b100)
        self.assertLess(b100, b293)
        self.assertLess(b293, b600)

        direct_si = debye_waller_from_debye_temp(28.085, 645.0, 293.0)
        self.assertGreater(direct_si, 0.0)
        info = debye_waller_info("O", temperature=293.0)
        self.assertEqual(info["atomic_number"], 8)
        self.assertEqual(info["symbol"], "O")
        self.assertGreater(info["rms_displacement_A"], 0.0)

    def test_temperature_and_layer_debye_overrides_in_scattering_and_workspace_cache(self):
        q = np.linspace(4.0, 6.0, 41)
        wavelength = 1.5406
        inst = Instrument(theta_m=2.0, theta=np.rad2deg(np.arcsin(q * wavelength / (4.0 * np.pi))))
        ws = DynamicWorkspace()

        stack_cold = [
            Layer(1, 1e6, "MgO_001_fractional.vasp"),
            Layer(1, 10, "Fe_fractional.vasp"),
        ]
        res_cold = calc_dynamic_density(
            q,
            wavelength,
            stack_cold,
            Control(pol=2, temperature=20.0, debye_waller_table="full"),
            inst,
            poscar_dir=STRUCTURE_DIR,
            form_factor_dir=FORM_FACTOR_DIR,
            workspace=ws,
        )
        res_hot = calc_dynamic_density(
            q,
            wavelength,
            stack_cold,
            Control(pol=2, temperature=700.0, debye_waller_table="full"),
            inst,
            poscar_dir=STRUCTURE_DIR,
            form_factor_dir=FORM_FACTOR_DIR,
            workspace=ws,
        )
        # Higher temperature increases Debye-Waller attenuation at high q.
        self.assertGreater(float(np.max(res_cold.refl)), float(np.max(res_hot.refl)))

        # Cache must also distinguish per-layer scalar & dict Debye-Waller overrides.
        stack_override_low = [
            Layer(1, 1e6, "MgO_001_fractional.vasp", debye_waller={"Mg": 0.2, "O": 0.2}),
            Layer(1, 10, "Fe_fractional.vasp", debye_waller=0.1),
        ]
        stack_override_high = [
            Layer(1, 1e6, "MgO_001_fractional.vasp", debye_waller={"Mg": 2.5, "O": 2.5}),
            Layer(1, 10, "Fe_fractional.vasp", debye_waller=2.5),
        ]
        dyn_low = calc_dynamic_density(
            q, wavelength, stack_override_low, Control(pol=2), inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, workspace=ws,
        )
        dyn_high = calc_dynamic_density(
            q, wavelength, stack_override_high, Control(pol=2), inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, workspace=ws,
        )
        self.assertGreater(float(np.max(dyn_low.refl)), float(np.max(dyn_high.refl)))

        kin_low = calc_kinematic(
            q, wavelength, stack_override_low, Control(pol=2, temperature=293.0), inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, absorption=True,
        )
        kin_high = calc_kinematic(
            q, wavelength, stack_override_high, Control(pol=2, temperature=293.0), inst,
            poscar_dir=STRUCTURE_DIR, form_factor_dir=FORM_FACTOR_DIR, absorption=True,
        )
        self.assertGreater(float(np.max(kin_low.refl)), float(np.max(kin_high.refl)))


class NativeCifTests(unittest.TestCase):
    _MGO_CIF = """# Test MgO rocksalt CIF with oxidation states & ESDs
data_MgO
_cell_length_a    4.212(2)
_cell_length_b    4.212(2)
_cell_length_c    4.212(2)
_cell_angle_alpha 90
_cell_angle_beta  90
_cell_angle_gamma 90
loop_
 _space_group_symop_operation_xyz
 'x, y, z'
 '-x, -y, z'
 '-x, y, -z'
 'x, -y, -z'
 'z, x, y'
 'y, z, x'
 'x+1/2, y+1/2, z'
 'x+1/2, y, z+1/2'
 'x, y+1/2, z+1/2'
 '-x+1/2, -y+1/2, z'
 '-x+1/2, y, -z+1/2'
 'x, -y+1/2, -z+1/2'
loop_
 _atom_site_label
 _atom_site_type_symbol
 _atom_site_fract_x
 _atom_site_fract_y
 _atom_site_fract_z
 Mg1 Mg2+ 0.0000 0.0000 0.0000
 O1  O2-  0.5000 0.5000 0.5000
"""

    _HEX_CIF = """data_HexTest
_cell_length_a    3.100
_cell_length_b    3.100
_cell_length_c    5.200
_cell_angle_alpha 90
_cell_angle_beta  90
_cell_angle_gamma 120
loop_
 _symmetry_equiv_pos_as_xyz
 'x, y, z'
 '-y, x-y, z'
 '-x+y, -x, z'
loop_
 _atom_site_label
 _atom_site_type_symbol
 _atom_site_fract_x
 _atom_site_fract_y
 _atom_site_fract_z
 Al1 Al 0.33333333 0.66666667 0.2500
"""

    def test_cif_symmetry_expansion_oxidation_tags_and_round_trip(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            mgo_path = tmp / "MgO_test.cif"
            mgo_path.write_text(self._MGO_CIF, encoding="utf-8")

            mgo = read_structure(mgo_path)
            ref_mgo = read_poscar("MgO_001_fractional.vasp", STRUCTURE_DIR)
            self.assertEqual(mgo.types, ("Mg", "O"))
            np.testing.assert_array_equal(mgo.type_counts, np.array([4, 4]))
            np.testing.assert_allclose(mgo.lattice, 4.212 * np.eye(3), atol=1e-6)
            self.assertEqual(ref_mgo.types, mgo.types)

            cif_out = write_cif(mgo, tmp / "MgO_roundtrip.cif", title="MgO_rt")
            mgo_rt = read_cif(cif_out)
            self.assertEqual(mgo_rt.types, mgo.types)
            np.testing.assert_array_equal(mgo_rt.type_counts, mgo.type_counts)
            np.testing.assert_allclose(mgo_rt.lattice, mgo.lattice, atol=1e-6)
            np.testing.assert_allclose(mgo_rt.positions, mgo.positions, atol=1e-6)

            hex_path = tmp / "HexTest.cif"
            hex_path.write_text(self._HEX_CIF, encoding="utf-8")
            hex_struct = read_cif(hex_path)
            self.assertEqual(hex_struct.types, ("Al",))
            np.testing.assert_array_equal(hex_struct.type_counts, np.array([1]))
            self.assertAlmostEqual(float(np.linalg.norm(hex_struct.a2)), 3.1, places=6)

    def test_cif_projection_scattering_and_viewer_dialog(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            mgo_cif = tmp / "MgO.cif"
            mgo_cif.write_text(self._MGO_CIF, encoding="utf-8")

            struct = read_structure(mgo_cif)
            projected = project_structure(struct, (0, 0, 1))
            self.assertAlmostEqual(projected.period, 4.212, places=4)

            q = np.linspace(2.5, 3.5, 21)
            wavelength = 1.5406
            inst = Instrument(
                theta_m=2.0,
                theta=np.rad2deg(np.arcsin(q * wavelength / (4.0 * np.pi))),
            )
            stack = [Layer(3, 1e6, mgo_cif)]
            dyn = calc_dynamic_density(
                q, wavelength, stack, Control(pol=2), inst, form_factor_dir=FORM_FACTOR_DIR
            )
            kin = calc_kinematic(
                q, wavelength, stack, Control(pol=2), inst, form_factor_dir=FORM_FACTOR_DIR,
                absorption=True,
            )
            self.assertTrue(np.all(np.isfinite(dyn.refl)))
            self.assertTrue(np.all(np.isfinite(kin.refl)))

            root = tk.Tk()
            root.withdraw()
            try:
                dialog = VaspCrystalDialog(root, initial_filename=mgo_cif)
                self.assertEqual(dialog.current_structure.types, ("Mg", "O"))
                exported = dialog.save_as_cif(tmp / "viewer_export.cif")
                self.assertIsNotNone(exported)
                self.assertTrue(exported.is_file())
            finally:
                root.destroy()


class WheelPackagingTests(unittest.TestCase):
    def test_built_wheel_runs_outside_repository_checkout(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            wheel_dir = tmp / "wheels"
            unpacked_dir = tmp / "site"
            work_dir = tmp / "cwd"
            wheel_dir.mkdir()
            unpacked_dir.mkdir()
            work_dir.mkdir()

            proc = subprocess.run(
                [sys.executable, "-m", "pip", "wheel", "--no-deps", str(REPOSITORY_ROOT), "-w", str(wheel_dir)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
            wheels = list(wheel_dir.glob("genl-*.whl"))
            self.assertEqual(len(wheels), 1)

            with zipfile.ZipFile(wheels[0], "r") as zf:
                names = set(zf.namelist())
                for expected in (
                    "genl/_data/assets/GenL_Logo.png",
                    "genl/_data/form_factors/ASF.DAT",
                    "genl/_data/form_factors/f1f2_BrennanCowanLong.dat",
                    "genl/_data/structures/Fe_fractional.vasp",
                    "genl/_data/stacks/fe_v_4_28_x11.json",
                    "genl/_data/examples/Fe-V.dat",
                ):
                    self.assertIn(expected, names)
                zf.extractall(unpacked_dir)

            env = os.environ.copy()
            env["PYTHONPATH"] = str(unpacked_dir)
            check = subprocess.run(
                [
                    sys.executable,
                    "-c",
                    (
                        "import numpy as np; "
                        "import genl, genl.paths as p; "
                        "assert str(p.DATA_ROOT.resolve()).startswith(" + repr(str(unpacked_dir.resolve())) + "), p.DATA_ROOT.resolve(); "
                        "assert p.LOGO_PATH.is_file(); "
                        "s = genl.read_structure('Fe_fractional.vasp', p.STRUCTURE_DIR); "
                        "q = np.linspace(4.2, 4.6, 5); "
                        "res = genl.calc_dynamic_density(q, 1.5406, "
                        "[genl.Layer(1, 1e6, 'MgO_001_fractional.vasp'), genl.Layer(1, 5, 'Fe_fractional.vasp')], "
                        "genl.Control(pol=2), genl.Instrument(theta_m=2.0), "
                        "poscar_dir=p.STRUCTURE_DIR, form_factor_dir=p.FORM_FACTOR_DIR); "
                        "assert np.all(np.isfinite(res.refl))"
                    ),
                ],
                cwd=str(work_dir),
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(check.returncode, 0, msg=check.stderr + check.stdout)
