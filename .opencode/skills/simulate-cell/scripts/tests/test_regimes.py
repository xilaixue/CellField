"""Risk and accuracy based routing tests, independent of CFD availability."""
import io
import json
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from cellfield import engine as eng
from cellfield.regimes import assess, pressure_loss
from cellfield.screen import cases, main, wetting_review
from cellfield.chat import main as chat


class Regimes(unittest.TestCase):
    def flow(self, name="electrolyte", **settings):
        cfg = cases()[name]
        cfg["flow"].update(settings)
        return assess(cfg)

    def test_regime_boundaries(self):
        for re, model in [(0.01,"stokes"),(.1,"laminar_ns"),(1,"laminar_ns"),
                           (2299,"laminar_ns"),(2300,"transition_envelope"),
                           (4000,"transition_envelope"),(4000.1,"turbulent_friction")]:
            with self.subTest(re=re):
                result = self.flow(diameter_m=1.,speed_m_s=re,rho_kg_m3=1.,mu_Pa_s=1.,roughness_m=0.)
                self.assertEqual(result["candidates"][0]["model"],model)

    def test_interval_and_flow_rate(self):
        pipe = cases()["electrolyte"]
        pipe["flow"].pop("speed_m_s")
        pipe["flow"].update(flow_m3_s=1e-6,diameter_m=[.001,.002])
        lo,hi = assess(pipe)["indicators"]["Re"]
        self.assertAlmostEqual(lo,4*1200*1e-6/(math.pi*.002*.002))
        self.assertAlmostEqual(hi,2*lo)
        self.assertEqual(self.flow("transition")["status"],"needs_review")
        self.assertFalse(self.flow("transition")["pipe_estimate_available"])

    def test_inputs_fail_closed(self):
        self.assertEqual(assess({})["status"],"needs_input")
        self.assertEqual(self.flow(mu_Pa_s=None)["status"],"needs_input")
        for kw in (dict(newtonian=1),dict(mu_Pa_s=0),dict(speed_m_s=[2.,1.]),
                   dict(rho_kg_m3=True),dict(mu_mPas=2),dict(speed_m_s=-1),
                   dict(flow_m3_s=.002),dict(mu_Pa_s=float("nan"))):
            with self.assertRaises(ValueError):
                self.flow(**kw)

    def test_nonpipe_rules(self):
        for g in ("duct","external","interface"):
            r = self.flow(geometry=g,height_m=.002,width_m=.005, gamma_N_m=.035)
            self.assertEqual(r["status"],"needs_review")
            self.assertNotEqual(r["candidates"][0]["model"],"laminar_ns")
            self.assertFalse(r["pipe_estimate_available"])

    def test_unsteady_and_unknown_driving(self):
        self.assertGreater(self.flow("pulsed")["indicators"]["Wo_max"],1)
        for kw in (dict(newtonian=False),dict(speed_m_s=0),dict(disturbed=True),
                   dict(steady=False),dict(fully_developed=False)):
            self.assertEqual(self.flow(**kw)["status"],"needs_review")

    def test_air_by_observable(self):
        self.assertAlmostEqual(self.flow("air")["indicators"]["Re"][1],8000.)
        self.assertEqual(self.flow("air")["candidates"][0]["model"],"turbulent_friction")
        self.assertEqual(self.flow("air_field")["candidates"][0]["model"],"rans")
        self.assertEqual(self.flow("air_eddies")["candidates"][0]["model"],"scale_resolving")
        self.assertEqual(self.flow("air",sound_m_s=None)["status"],"needs_input")
        for kw in (dict(density_change_pct=20.),dict(mean_free_path_m=.001),
                   dict(speed_m_s=150.),dict(mean_free_path_m=.00012)):
            self.assertEqual(self.flow("air",**kw)["status"],"needs_review")

    def test_porous_does_not_use_pipe_thresholds(self):
        w = self.flow("wetting")
        self.assertIn("Re_pore",w["indicators"])
        self.assertNotIn("Re",w["indicators"])
        self.assertAlmostEqual(w["indicators"]["Re_pore"][1],6.4e-6)
        self.assertEqual(w["candidates"][0]["model"],"washburn")
        for kw in (dict(vented=False),dict(angle_deg=90.),dict(angle_deg=125.),
                   dict(speed_m_s=1.),dict(elevation_m=10.)):
            self.assertEqual(self.flow("wetting",**kw)["candidates"][0]["model"],"two_phase_porous")
        self.assertEqual(self.flow("saturated")["candidates"][0]["model"],"darcy")
        self.assertEqual(self.flow("saturated",beta_1_m=1e15)["candidates"][0]["model"],"darcy_forchheimer")

    def test_multiple_physics(self):
        c = cases()["coupled"]
        self.assertAlmostEqual(assess(c)["indicators"]["Pe_mass"][1], 2.)
        self.assertEqual([v["model"] for v in assess(c)["candidates"]],[
            "washburn","spatial_heat","concentrated_solution_advection","symmetric_bv"])
        c["heat"].update(target="average",uniform=True)
        c["transport"].update(speed_m_s=0.,species="dilute_ion")
        c["kinetics"].update(j_A_m2=.0001)
        self.assertEqual([v["model"] for v in assess(c)["candidates"]],[
            "washburn","lumped","nernst_planck","linear_bv"])
        c["heat"]["h_W_m2K"]=120.
        self.assertEqual(assess(c)["candidates"][1]["model"],"spatial_heat")
        c["kinetics"]["symmetric"]=False
        self.assertEqual(assess(c)["candidates"][-1]["model"],"coupled_kinetics")

    def test_ranking_needs_user_tolerance(self):
        c = cases()["ranking"]
        self.assertEqual(assess(c)["status"],"needs_input")
        self.assertEqual(assess(c)["suggested_pct"],.5)
        c["tolerance_pct"] = 3
        self.assertEqual(assess(c)["status"],"needs_review")
        c["tolerance_pct"] = .5
        self.assertEqual(assess(c)["status"],"candidate")
        self.assertFalse(assess(c)["accuracy_certified"])

    def test_review_and_mixed_phases(self):
        c = cases()["electrolyte"]
        c["purpose"]="validation"
        self.assertEqual(assess(c)["status"],"needs_input")
        self.assertFalse(assess(c)["pipe_estimate_available"])
        with self.assertRaises(ValueError):
            self.flow(vented=False)
        for value in [2300*(1-1e-15),4000*(1+1e-15)]:
            r=self.flow(diameter_m=1.,speed_m_s=value,mu_Pa_s=1.,rho_kg_m3=1.)
            self.assertEqual(r["candidates"][0]["model"],"transition_envelope")

    def test_separate_error_gates(self):
        c = cases()["refine"]
        self.assertIn("离散变化",assess(c)["cautions"][0])
        c["evidence"].update(coarse=3190., alternate=3300.)
        self.assertIn("模型差异",assess(c)["cautions"][0])
        c["evidence"].update(alternate=3205., residual_ok=False)
        self.assertEqual(assess(c)["status"],"needs_review")
        c["evidence"]["residual_ok"]=True
        c["purpose"]="validation"
        self.assertEqual(assess(c)["status"],"needs_input")
        c["evidence"].update(measured=3160.,measurement_uncertainty=40.)
        self.assertEqual(assess(c)["status"],"needs_review")
        c["evidence"]["measurement_uncertainty"]=2.
        self.assertEqual(assess(c)["status"],"candidate")
        self.assertFalse(assess(c)["accuracy_certified"])

    def test_pressure_laws(self):
        c = cases()["electrolyte"]
        self.assertAlmostEqual(pressure_loss(c,demo=True)["pressure_loss_Pa"],3200.)
        c = cases()["air"]
        coarse = pressure_loss(c,demo=True)
        self.assertAlmostEqual(coarse["pressure_loss_Pa"],284.48,delta=.03)
        f = coarse["darcy_factor"]
        residual = 1/math.sqrt(f)+2*math.log10(1e-4/3.7+2.51/8000/math.sqrt(f))
        self.assertLess(abs(residual),.0004)
        c["tolerance_pct"]=.001
        c["flow"]["density_change_pct"]=.0001
        self.assertGreater(pressure_loss(c,demo=True)["iterations"],coarse["iterations"])
        for name in ("trapped","wetting","transition","refine","air_field","ranking"):
            with self.assertRaises(ValueError):
                pressure_loss(cases()[name],demo=True)

    def test_pressure_approval_binding(self):
        c = cases()["electrolyte"]
        with self.assertRaises(ValueError):
            pressure_loss(c,assess(c)["digest"])
        c["source"]="local test fixture"
        tag=assess(c)["digest"]
        self.assertEqual(pressure_loss(c,tag)["mode"],"study")
        c["flow"]["diameter_m"] *= 2
        with self.assertRaises(ValueError):
            pressure_loss(c,tag)

    def test_real_wetting_blocks_bad_assumptions(self):
        c = eng.template("wetting")
        c["params"] = eng.template("wetting",True)["params"]
        c["sources"] = dict.fromkeys(c["params"],"fixture")
        self.assertTrue(eng.validate(c,False))
        c["wetting_context"].update(rho_kg_m3=1200.,superficial_upper_m_s=5e-4,vented=True,
            resistance_known=True, newtonian=True,quasi_steady=True,no_lateral_exchange=True,
            elevation_m=0.,tolerance_pct=5.,source="fixture")
        self.assertEqual(eng.validate(c,False),[])
        c["approval"]=eng.digest(c)
        self.assertEqual(eng.run(c)["assessment"]["status"],"candidate")
        too_slow=dict(c,wetting_context=dict(c["wetting_context"],superficial_upper_m_s=1e-5))
        too_slow["approval"]=eng.digest(too_slow)
        with self.assertRaisesRegex(ValueError,"速度上界"):
            eng.run(too_slow)
        for k in ("vented","resistance_known","quasi_steady","no_lateral_exchange","newtonian"):
            cfg = dict(c,wetting_context=dict(c["wetting_context"],**{k:False}))
            cfg["approval"]=eng.digest(cfg)
            with self.assertRaises(ValueError):
                eng.run(cfg)

    def test_chat_and_cli(self):
        with tempfile.TemporaryDirectory() as folder:
            f = Path(folder)/"input.json"
            f.write_text(json.dumps(cases()["transition"]))
            for func,args in ((main,[str(f)]),(chat,["--assess",str(f)])):
                with redirect_stdout(io.StringIO()) as s:
                    self.assertEqual(func(args),3)
                result = json.loads(s.getvalue())
                self.assertFalse(result["calculated"])
                self.assertEqual(result["kind"],"assessment")
            self.assertEqual(len(list(Path(folder).iterdir())),1)
