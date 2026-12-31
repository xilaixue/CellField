"""Regression tests for numerical conventions, including deliberate sign errors."""
import io
import json
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

import numpy as np

import sim
from cellfield import fundamentals as b


class ElectrochemicalReferences(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = b.evaluate()

    def test_convention_and_ambiguity(self):
        a = np.array([-2., 0., 1.])
        np.testing.assert_array_equal(b.cathodic_current(a, positive="anodic"), [2., 0., -1.])
        np.testing.assert_array_equal(b.cathodic_current(a, positive="cathodic"), [-2., 0., 1.])
        with self.assertRaises(ValueError):
            b.cathodic_current(a, positive=None)

    def test_reference_values(self):
        rec = self.result["records"]
        self.assertTrue(all(self.result["checks"].values()))
        self.assertEqual(set(rec), set(self.result["checks"]))
        for name in ("moving_thickness", "separator_thickness"):
            self.assertAlmostEqual(rec[name]["observed"], .16168260664, places=8)
        self.assertAlmostEqual(rec["film_limit"]["observed"], 1.9297066424, places=8)
        self.assertAlmostEqual(rec["rc_current_at_tau"]["observed"], .0018393972, places=10)
        self.assertAlmostEqual(rec["rc_charge_at_tau"]["observed"], 6.321205588e-7, places=13)

    def test_cv_sign_fault(self):
        original = b.run
        def invert(cfg):
            result = original(cfg)
            if cfg["model"] == "cv":
                result["series"]["电流密度 (mA/cm²)"] *= -1
            return result
        with patch.object(b, "run", side_effect=invert):
            checks = b.evaluate()["checks"]
        self.assertFalse(checks["cv_peak_directions"])
        self.assertFalse(checks["cv_cathodic_peak"])

    def test_eis_sign_fault(self):
        original = b.run
        def invert(cfg):
            result = original(cfg)
            if cfg["model"] == "eis":
                result["series"]["−Z″ (Ω)"] *= -1
            return result
        with patch.object(b, "run", side_effect=invert):
            self.assertFalse(b.evaluate()["checks"]["eis_complex_residual"])

    def test_cli_status(self):
        for success, code in [(True, 0), (False, 3)]:
            buf = io.StringIO()
            with patch.object(b, "evaluate", return_value={"checks":{"test":success}}), redirect_stdout(buf):
                self.assertEqual(sim.main(["fundamentals"]), code)
            self.assertEqual(json.loads(buf.getvalue())["checks"]["test"], success)

    def test_cv_original_and_corrected_are_distinct(self):
        r = b.run(b.template("cv", True))
        m, s = r["metrics"], r["series"]
        self.assertAlmostEqual(m["原始峰幅比 (1)"], .7206118, places=6)
        self.assertAlmostEqual(m["校正峰幅比 (1)"], 1., places=6)
        self.assertAlmostEqual(m["Nicholson 估计峰幅比 (1)"], 1.00609, places=5)
        np.testing.assert_allclose(s["电流密度 (mA/cm²)"],
            s["正扫延续项 (mA/cm²)"] + s["扣除延续项后的电流密度 (mA/cm²)"], atol=1e-12)
        self.assertAlmostEqual(m["还原峰至半峰电位差 (mV)"], 56.5, delta=.6)

    def test_cv_invalid_or_unresolved_window(self):
        for patch_data in (dict(window_mV=10.), dict(steps=30)):
            cfg = b.template("cv", True)
            cfg["params"].update(patch_data)
            r = b.run(cfg)
            self.assertFalse(all(r["checks"].values()))
            self.assertNotIn("校正峰幅比 (1)", r["metrics"])
            self.assertNotIn("Nicholson 估计峰幅比 (1)", r["metrics"])

    def test_cv_temperature_and_turnaround(self):
        cold = b.template("cv", True)
        cold["params"].update(temperature_C=-10.)
        r = b.run(cold)
        self.assertNotIn("Nicholson 估计峰幅比 (1)", r["metrics"])
        self.assertLess(r["metrics"]["还原峰至半峰电位差 (mV)"], 55.)
        checks = self.result["records"]
        self.assertGreater(checks["cv_separation_200"]["observed"], checks["cv_separation_300"]["observed"])

    def test_eis_boundary_is_not_an_arc_peak(self):
        cfg = b.template("eis", True)
        cfg["params"].update(rd_ohm=0., rs_ohm=3., rct_ohm=100., cdl_mF=1.,
                             fmin_Hz=100., fmax_Hz=1e4)
        r = b.run(cfg)
        self.assertNotIn("窗内虚部峰频率 (Hz)", r["metrics"])
        self.assertAlmostEqual(r["metrics"]["理想单弧理论峰频率 (Hz)"], 5/np.pi)
        cfg["params"]["rd_ohm"] = 10.
        self.assertNotIn("理想单弧理论峰频率 (Hz)", b.run(cfg)["metrics"])

    def test_finite_diffusion_is_not_semi_infinite_at_dc(self):
        cfg = b.template("eis", True)
        cfg["params"].update(fmin_Hz=1e-8, fmax_Hz=1e8)
        r = b.run(cfg)
        z = r["series"]["Z′ (Ω)"]
        self.assertAlmostEqual(z[0], .165, places=8)
        self.assertAlmostEqual(z[-1], .02, places=7)

    def test_planar_limits(self):
        r = self.result["records"]
        self.assertAlmostEqual(r["cottrell_250"]["observed"]/r["cottrell_1000"]["observed"], 2., delta=.005)
        self.assertAlmostEqual(r["charge_1000"]["observed"]/r["charge_250"]["observed"], 2., delta=.005)
        self.assertAlmostEqual(r["constant_flux_surface_1000"]["observed"], 0., delta=.001)

    def test_pulse_interrupt_without_ohmic_resistance(self):
        cfg = b.template("gitt", True)
        cfg["params"]["asr_25C"] = 0.
        r = b.run(cfg)
        self.assertEqual(r["metrics"]["瞬时欧姆回升 (mV)"], 0.)
        self.assertGreater(r["metrics"]["模型瞬时动力学回升 (mV)"], 0.)
        self.assertGreater(r["metrics"]["静置扩散回升 (mV)"], 0.)
