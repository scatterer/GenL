import copy
from pathlib import Path
import tempfile
import threading
import tkinter as tk
import unittest

import numpy as np
from matplotlib.backend_bases import MouseEvent

from genl import (
    Control,
    Instrument,
    Layer,
    StackDefinition,
    StackModel,
    __version__,
    calc_dynamic_density,
    gauss_conv,
)
from genl.crystal_viewer import available_poscar_files
from genl.fit_models import DynamicModel
from genl.gui import (
    SAMPLES,
    FitApp,
    FitUpdate,
    KinematicModel,
    dynamic_bounds_and_start,
    kinematic_bounds_and_start,
    load_sample_data,
)
from genl.paths import EXAMPLE_DATA_DIR, FORM_FACTOR_DIR, STACK_DIR, STRUCTURE_DIR


def _collect_texts(widget: tk.Misc) -> list[str]:
    texts: list[str] = []
    for child in widget.winfo_children():
        try:
            text = child.cget("text")
            if text:
                texts.append(str(text))
        except tk.TclError:
            pass
        texts.extend(_collect_texts(child))
    return texts


class GuiAndBugRegressionTests(unittest.TestCase):
    def test_bug1_superlattice_xrd_fit_thread_then_xrr_simulate_with_numba(self):
        defn = StackDefinition.load(STACK_DIR / "fe_v_4_28_x11.json")
        xrd_data = np.loadtxt(EXAMPLE_DATA_DIR / "Fe-V.dat")
        m_xrd = StackModel(defn, xrd_data[:, 0], xrd_data[:, -1], model="dynamic")

        errors: list[Exception] = []

        def worker() -> None:
            try:
                m_xrd.objective(defn.start)
                m_xrd.objective(defn.start * 1.001)
            except Exception as exc:  # pragma: no cover - regression check
                errors.append(exc)

        thread = threading.Thread(target=worker)
        thread.start()
        thread.join()
        self.assertEqual(errors, [])

        pred_xrd = m_xrd.predict(defn.start)
        self.assertTrue(np.all(np.isfinite(pred_xrd)))

        # Now load XRR data starting at 2theta = 0.0 (q = 0.0) and simulate on main thread.
        xrr_twotheta = np.linspace(0.0, 8.0, 401)
        m_xrr = StackModel(defn, xrr_twotheta, model="dynamic")
        pred_xrr = m_xrr.predict(defn.start)
        self.assertTrue(np.all(np.isfinite(pred_xrr)))
        self.assertIsNotNone(m_xrr.last_rho_e)
        self.assertTrue(np.all(np.isfinite(m_xrr.last_rho_e)))

        # Reflection backend at q=0 returns physical total external reflection R(0) = 1.0
        q_xrr = 4.0 * np.pi / 1.5406 * np.sin(np.deg2rad(xrr_twotheta[:10] / 2.0))
        stack = [Layer(1, 1e6, "MgO_001_fractional.vasp"), Layer(1, 10, "Fe_fractional.vasp")]
        res_xrr = calc_dynamic_density(
            q_xrr,
            1.5406,
            stack,
            Control(pol=2),
            Instrument(theta_m=2.0),
            STRUCTURE_DIR,
            FORM_FACTOR_DIR,
            propagation_backend="reflection",
        )
        self.assertTrue(np.all(np.isfinite(res_xrr.refl)))
        self.assertAlmostEqual(float(res_xrr.refl[0]), 1.0, places=10)

        # gauss_conv adaptive padding for fine grids & duplicate spacing
        fine_x = np.linspace(0.0, 1.0, 120)
        fine_y = np.ones_like(fine_x)
        self.assertEqual(gauss_conv(fine_x, fine_y, 0.2).shape, fine_y.shape)
        dup_x = np.array([0.0, 0.0, 0.1, 0.2, 0.3])
        dup_y = np.ones_like(dup_x)
        self.assertEqual(gauss_conv(dup_x, dup_y, 0.05).shape, dup_y.shape)

    def test_bug2_version_number_displayed_in_about_dialog(self):
        self.assertTrue(__version__)
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            dialog = app._show_launch_dialog()
            root.update()
            dialogs = [w for w in root.winfo_children() if isinstance(w, tk.Toplevel)]
            self.assertGreaterEqual(len(dialogs), 1)
            all_texts = " ".join(text for d in dialogs for text in _collect_texts(d))
            self.assertIn(f"Version {__version__}", all_texts)
            for d in dialogs:
                d.destroy()
        finally:
            root.destroy()

    def test_bug3_zoom_preserved_across_updates_and_home_restores_full_range(self):
        root = tk.Tk()
        root.geometry("1200x900")
        root.withdraw()
        try:
            app = FitApp(root)
            root.update()
            app._draw_experimental_preview()
            root.update()

            twotheta = np.linspace(59.0, 68.0, 181)
            q = 4.0 * np.pi / 1.5406 * np.sin(np.deg2rad(twotheta / 2.0))
            observed = 10.0 + 100.0 * np.exp(-((twotheta - 65.0) ** 2))
            predicted = 10.0 + 95.0 * np.exp(-((twotheta - 65.0) ** 2))
            z = np.linspace(-5.0, 105.0, 220)
            rho = np.ones_like(z, dtype=complex) * 2.0

            update = FitUpdate(
                phase="simulation",
                cost=0.1,
                twotheta=twotheta,
                q=q,
                observed=observed,
                predicted=predicted,
                params=np.zeros(10),
                density_z=z,
                density_rho_e=rho,
            )
            app._apply_update(update)
            root.update()

            full_fit_xlim = app.fit_axis.get_xlim()
            full_den_xlim = app.density_axis.get_xlim()
            self.assertGreater(full_fit_xlim[1] - full_fit_xlim[0], 8.0)

            # All 4 spines should show ticks
            self.assertTrue(app.fit_axis.xaxis.majorTicks[0].tick2line.get_visible())
            self.assertTrue(app.fit_axis.yaxis.majorTicks[0].tick2line.get_visible())
            self.assertTrue(app.density_axis.xaxis.majorTicks[0].tick2line.get_visible())
            self.assertTrue(app.density_axis.yaxis.majorTicks[0].tick2line.get_visible())

            # Simulate zoom interaction via toolbar
            app.plot_toolbar.zoom()
            bbox = app.fit_axis.bbox
            x0, y0 = bbox.x0 + bbox.width * 0.25, bbox.y0 + bbox.height * 0.25
            x1, y1 = bbox.x0 + bbox.width * 0.65, bbox.y0 + bbox.height * 0.75
            MouseEvent("button_press_event", app.canvas, x0, y0, 1)._process()
            MouseEvent("motion_notify_event", app.canvas, x1, y1, buttons={1})._process()
            MouseEvent("button_release_event", app.canvas, x1, y1, 1)._process()
            root.update()

            zoomed_xlim = app.fit_axis.get_xlim()
            self.assertLess(zoomed_xlim[1] - zoomed_xlim[0], full_fit_xlim[1] - full_fit_xlim[0])

            # Subsequent update on same dataset preserves zoom
            app._apply_update(update)
            root.update()
            np.testing.assert_allclose(app.fit_axis.get_xlim(), zoomed_xlim, rtol=1e-6)
            np.testing.assert_allclose(app.density_axis.get_xlim(), full_den_xlim, rtol=1e-6)

            # Home restores full data range (not [0, 1])
            app.plot_toolbar.home()
            root.update()
            np.testing.assert_allclose(app.fit_axis.get_xlim(), full_fit_xlim, rtol=1e-4)
        finally:
            root.destroy()

    def test_bug4_and_bug5_kinematic_density_and_matched_intensities(self):
        # Single-film Fe 10 nm: KinematicModel vs DynamicModel
        sample = SAMPLES["Fe 10 nm"]
        tt, obs = load_sample_data(58.92, 68.0, EXAMPLE_DATA_DIR / "Example_data_10nmFe.txt")
        kin_model = KinematicModel(tt, obs, sample)
        dyn_model = DynamicModel(tt, obs)
        _, kin_start = kinematic_bounds_and_start(sample, False, False)
        _, dyn_start = dynamic_bounds_and_start(sample, False, False)

        # Share identical scale & background
        self.assertAlmostEqual(float(kin_start[3]), float(dyn_start[5]), places=4)
        pred_kin = kin_model.predict(kin_start)
        pred_dyn = dyn_model.predict(dyn_start)
        ratio_film = float(np.max(pred_kin)) / float(np.max(pred_dyn))
        self.assertGreater(ratio_film, 0.7)
        self.assertLess(ratio_film, 1.3)

        # KinematicModel exposes finite electron density
        self.assertIsNotNone(kin_model.last_z)
        self.assertIsNotNone(kin_model.last_rho_e)
        self.assertTrue(np.all(np.isfinite(kin_model.last_rho_e)))
        self.assertGreater(float(np.max(np.real(kin_model.last_rho_e))), 0.0)

        # Superlattice Fe/V: StackModel kinematic vs dynamic match intensity & density
        defn = StackDefinition.load(STACK_DIR / "fe_v_4_28_x11.json")
        xrd = np.loadtxt(EXAMPLE_DATA_DIR / "Fe-V.dat")
        s_kin = StackModel(defn, xrd[:, 0], xrd[:, -1], model="kinematic")
        s_dyn = StackModel(defn, xrd[:, 0], xrd[:, -1], model="dynamic")
        p_s_kin = s_kin.predict(defn.start)
        p_s_dyn = s_dyn.predict(defn.start)
        ratio_stack = float(np.max(p_s_kin)) / float(np.max(p_s_dyn))
        self.assertGreater(ratio_stack, 0.7)
        self.assertLess(ratio_stack, 1.3)
        self.assertIsNotNone(s_kin.last_z)
        self.assertIsNotNone(s_kin.last_rho_e)
        np.testing.assert_allclose(s_kin.last_z, s_dyn.last_z)
        np.testing.assert_allclose(s_kin.last_rho_e, s_dyn.last_rho_e)

        # GUI switching Dynamic <-> Kinematic in Superlattice keeps the same scale
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            app.stack_enabled_var.set(True)
            app._set_stack_document(defn.document, sync_calculation=True)
            dyn_scale = app.dynamic_intensity_start_var.get()
            app.model_var.set("Kinematic")
            root.update()
            doc = app._stack_document_from_controls()
            self.assertAlmostEqual(float(doc["calculation"]["intensity_scale"]), float(dyn_scale))
        finally:
            root.destroy()

    def test_bug6_vasp_viewer_integration_in_gui(self):
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            dialog = app._open_crystal_viewer(
                "Fe_fractional.vasp",
                target_var=app.film_filename_var,
                direction_var=app.film_direction_var,
            )
            root.update()
            self.assertIn("Fe", dialog.raw_text.get("1.0", tk.END))
            with tempfile.TemporaryDirectory() as directory:
                out_path = Path(directory) / "custom_proj.vasp"
                dialog.save_projected_vasp(output_path=out_path, use_in_layer=True)
                self.assertEqual(app.film_filename_var.get(), str(out_path.resolve()))
                self.assertEqual(app.film_direction_var.get(), "3")
                app._refresh_poscar_choices()
                self.assertIn(str(out_path.resolve()), app.film_structure_combo.cget("values"))
            self.assertTrue(len(available_poscar_files()) > 0)
        finally:
            root.destroy()

    def test_bug7_superlattice_roughness_models_and_gui_round_trip(self):
        defn_clean = StackDefinition.load(STACK_DIR / "fe_v_4_28_x11.json")
        doc_rough = copy.deepcopy(defn_clean.document)
        doc_rough["sequence"]["layers"][1]["sigma"] = 1.0
        doc_rough["sequence"]["layers"][1]["roughness"] = True
        doc_rough["calculation"]["substrate_roughness"] = 0.8
        doc_rough["fit_parameters"].extend(
            [
                {"target": "Fe.sigma", "min": 0.0, "max": 3.0},
                {"target": "calculation.substrate_roughness", "min": 0.0, "max": 3.0},
            ]
        )
        defn_rough = StackDefinition(defn_clean.path, doc_rough)

        xrd = np.loadtxt(EXAMPLE_DATA_DIR / "Fe-V.dat")
        twotheta = xrd[::4, 0]

        for mode in ("dynamic", "kinematic"):
            m_clean = StackModel(defn_clean, twotheta, model=mode)
            m_rough = StackModel(defn_rough, twotheta, model=mode)
            y_clean = m_clean.predict(defn_clean.start)
            y_rough = m_rough.predict(defn_rough.start)
            self.assertTrue(np.all(np.isfinite(y_rough)))
            self.assertFalse(np.allclose(y_clean, y_rough))
            self.assertIsNotNone(m_rough.last_rho_e)
            self.assertTrue(np.all(np.isfinite(m_rough.last_rho_e)))
            self.assertFalse(
                np.allclose(
                    np.real(m_clean.last_rho_e[: len(m_clean.last_rho_e)]),
                    np.real(m_rough.last_rho_e[: len(m_clean.last_rho_e)]),
                )
            )

        # Direct calc_dynamic_density roughness averaging works (previously NotImplementedError)
        q = 4.0 * np.pi / 1.5406 * np.sin(np.deg2rad(twotheta[:20] / 2.0))
        res_r = calc_dynamic_density(
            q,
            1.5406,
            [
                Layer(1, 1e6, "MgO_001_fractional.vasp"),
                Layer(1, 10, "Fe_fractional.vasp", roughness=True, sigma=1.2),
            ],
            Control(pol=2),
            Instrument(theta_m=2.0),
            STRUCTURE_DIR,
            FORM_FACTOR_DIR,
        )
        self.assertTrue(np.all(np.isfinite(res_r.refl)))

        # GUI round trip for superlattice roughness controls
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            app.stack_enabled_var.set(True)
            app._set_stack_document(doc_rough, sync_calculation=True)
            self.assertAlmostEqual(float(app.stack_substrate_rough_start_var.get()), 0.8)
            self.assertTrue(app.stack_substrate_rough_fit_enabled_var.get())
            fe_row = next(
                v for v in app.stack_row_vars if v["name"].get() == "Fe"
            )
            self.assertAlmostEqual(float(fe_row["sigma"].get()), 1.0)
            self.assertTrue(fe_row["sigma_fit_enabled"].get())

            round_tripped = app._stack_document_from_controls()
            self.assertAlmostEqual(float(round_tripped["calculation"]["substrate_roughness"]), 0.8)
            fe_spec = next(
                layer for layer in round_tripped["sequence"]["layers"] if layer["name"] == "Fe"
            )
            self.assertAlmostEqual(float(fe_spec["sigma"]), 1.0)
            self.assertTrue(bool(fe_spec["roughness"]))
            targets = {p["target"] for p in round_tripped["fit_parameters"]}
            self.assertIn("Fe.sigma", targets)
            self.assertIn("calculation.substrate_roughness", targets)

            config = app._build_run_config()
            gui_defn = StackDefinition(
                Path(str(config["stack_path"])),
                copy.deepcopy(config["stack_document"]),
            )
            app._set_fit_result_values(config, gui_defn.start)
            self.assertAlmostEqual(float(app.stack_substrate_rough_fit_var.get()), 0.8)
            self.assertAlmostEqual(float(fe_row["sigma_fit"].get()), 1.0)
        finally:
            root.destroy()

    def test_draggable_range_indicators_and_live_preview(self):
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            app.root.update()
            app.live_preview_var.set(True)
            app.simulate_pattern()
            first_update = app.last_update
            self.assertIsNotNone(first_update)

            indicator = next(
                ind for ind in app.range_indicators if ind.start_var is app.film_n_start_var
            )
            lower = float(indicator.min_var.get())
            upper = float(indicator.max_var.get())
            # Trigger value updates at 25%, right-clamped (> width), and wheel nudge.
            width = max(indicator.canvas.winfo_width(), 96)
            mid_val = app._value_from_indicator_x(indicator, 0.5 * width)
            self.assertIsNotNone(mid_val)
            self.assertGreater(mid_val, lower)
            self.assertLess(mid_val, upper)

            app._set_indicator_value(indicator, upper + 50.0, trigger_live=False)
            self.assertAlmostEqual(float(indicator.start_var.get()), upper, places=5)

            app._set_indicator_value(indicator, lower + 0.35 * (upper - lower), trigger_live=True, immediate=True)
            app.root.update()
            self.assertIsNotNone(app.last_update)
            self.assertIsNot(app.last_update, first_update)
            self.assertFalse(np.allclose(app.last_update.predicted, first_update.predicted))

            # Blocked while running a fit.
            frozen_val = indicator.start_var.get()
            app.running = True
            app._set_indicator_value(indicator, lower, trigger_live=False)
            self.assertEqual(indicator.start_var.get(), frozen_val)
            app.running = False
        finally:
            root.destroy()

    def test_gui_temperature_and_debye_table_round_trip(self):
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            app.temperature_var.set("120.0")
            app.debye_table_var.set("matlab")
            cfg = app._build_run_config()
            self.assertAlmostEqual(float(cfg["temperature"]), 120.0)
            self.assertEqual(cfg["debye_waller_table"], "matlab")

            doc = app._project_document()
            app.temperature_var.set("293.0")
            app.debye_table_var.set("full")
            app._apply_project_setup(doc["setup"], doc["display"])
            self.assertAlmostEqual(float(app.temperature_var.get()), 120.0)
            self.assertEqual(app.debye_table_var.get(), "matlab")

            app.stack_enabled_var.set(True)
            stack_doc = app._stack_document_from_controls()
            self.assertAlmostEqual(float(stack_doc["calculation"]["temperature"]), 120.0)
            self.assertEqual(stack_doc["calculation"]["debye_waller_table"], "matlab")
        finally:
            root.destroy()

    def test_main_pane_sidebar_visible_on_launch(self):
        root = tk.Tk()
        app = FitApp(root)
        try:
            def check_and_quit() -> None:
                root.update_idletasks()
                self.assertGreaterEqual(app.main_pane.sashpos(0), 500)
                self.assertGreaterEqual(app.sidebar.winfo_width(), 500)
                self.assertGreaterEqual(app.plot_frame.winfo_width(), 500)
                root.quit()

            root.after(250, check_and_quit)
            root.mainloop()
        finally:
            root.destroy()

    def test_default_kinematic_example_fits_monotonically_to_completion(self):
        root = tk.Tk()
        root.withdraw()
        try:
            app = FitApp(root)
            root.update()
            app._draw_experimental_preview()
            root.update()

            # Selecting Dynamic or Kinematic switches to the corresponding active parameter tab.
            self.assertEqual(
                app.film_parameter_tabs.index(app.film_parameter_tabs.select()),
                1,
            )
            app.model_var.set("Kinematic")
            root.update()
            self.assertEqual(
                app.film_parameter_tabs.index(app.film_parameter_tabs.select()),
                0,
            )

            # Kinematic and Dynamic default calculation bounds match.
            self.assertEqual(app.kin_scale_start_var.get(), app.dynamic_intensity_start_var.get())
            self.assertEqual(app.kin_bkg_b_start_var.get(), app.dynamic_bkg_b_start_var.get())

            # Default example window stays aligned on [58.92, 68].
            self.assertAlmostEqual(float(app.min_var.get()), 58.92, places=2)
            self.assertAlmostEqual(float(app.max_var.get()), 68.0, places=2)

            app.seed_var.set("2")
            config = app._build_run_config()
            app._fit_worker(config)

            updates = []
            done_payload = None
            while not app.queue.empty():
                kind, payload = app.queue.get_nowait()
                if kind == "update":
                    updates.append(payload)
                elif kind == "done":
                    done_payload = payload
                elif kind == "error":
                    self.fail(f"Fit failed unexpectedly: {payload}")

            self.assertIsNotNone(done_payload)
            self.assertGreaterEqual(len(updates), 3)
            costs = [u.cost for u in updates]
            for prev, curr in zip(costs, costs[1:]):
                self.assertLessEqual(curr, prev + 1e-12)
            self.assertLess(costs[-1], 0.08)
        finally:
            root.destroy()
