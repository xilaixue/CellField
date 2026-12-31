"""Numerical recovery, failure gates, batch approval, and statistical controls."""
from contextlib import redirect_stdout, redirect_stderr
import csv
from io import StringIO
import json
from pathlib import Path
import unittest
import numpy as np
from cellfield.analysis import compare, design, fit, main, optimize, run_design, sensitivity
from cellfield.fit_design import evaluate

D = Path(__file__).resolve().parents[2]/"assets"/"calibration"


def settings(name):
    return json.loads((D/(name+".json")).read_text(encoding="utf-8"))


def observations(name):
    with open(D/(name+".csv"), encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


class Inversion(unittest.TestCase):
    def test_eis(self):
        r = fit("eis", observations("eis"), settings("eis"), observations("eis_holdout"))
        np.testing.assert_allclose(list(r["fit_candidates"].values()), [20., 250., .00004], rtol=1e-6)
        self.assertEqual(r["status"], "screen_passed")
        self.assertLess(r["holdout"]["rmse"], 1.e-9)
        self.assertEqual(r["local_rank"], 3)

    def test_eis_rejects_unsigned_imaginary(self):
        data = observations("eis")
        for row in data:
            row["Zim_ohm"] = -float(row["Zim_ohm"])
        with self.assertRaisesRegex(ValueError, "负虚部"):
            fit("eis", data, settings("eis"))
        data = observations("eis")
        data[0]["Zim_ohm"] = 1e-6
        self.assertEqual(fit("eis", data, settings("eis"))["status"], "needs_review")

    def test_independence(self):
        self.assertRaises(ValueError, fit, "eis", observations("eis"), settings("eis"), observations("eis"))
        data = observations("eis_holdout")
        data[1]["Zim_ohm"] = 100
        r = fit("eis", observations("eis"), settings("eis"), data)
        self.assertEqual(r["status"], "needs_review")

    def test_thermal(self):
        rows = [dict(t_s=t, T_K=298.15+5*(1-np.exp(-t/50))) for t in range(0, 301, 10)]
        r = fit("thermal", rows, settings("thermal"))
        np.testing.assert_allclose(list(r["fit_candidates"].values()), [2., 100.], rtol=1e-6)
        self.assertEqual(r["status"], "candidate_only")
        s = settings("thermal")
        s["fixed"].update(P_W=0., T0_K=303.15)
        rows = [dict(t_s=t, T_K=298.15+5*np.exp(-t/50)) for t in range(0, 301, 10)]
        self.assertEqual(fit("thermal", rows, s)["status"], "needs_review")

    def test_profile(self):
        rows = [dict(x_um=x, h_um=.5+3*np.exp(-(x-1)**2/8)) for x in range(-10, 11)]
        r = fit("profile", rows, settings("profile"))
        np.testing.assert_allclose(list(r["fit_candidates"].values()), [.5, 3., 1., 2.], rtol=1e-6)

    def test_gitt(self):
        rows = [dict(t_s=t, U_V=3.1-.002*np.sqrt(t/np.pi)) for t in range(1, 21)]
        s = settings("gitt")
        r = fit("gitt", rows, s)
        np.testing.assert_allclose(list(r["fit_candidates"].values()), [3.1, 1.e-14], rtol=1e-6)
        self.assertEqual(r["status"], "candidate_only")
        s["fixed"]["L_m"] = 1.e-7
        self.assertEqual(fit("gitt", rows, s)["status"], "needs_review")
        s["fixed"]["L_m"] = 1.e-5
        del s["fixed"]["J_mol_m2_s"]
        self.assertRaises(ValueError, fit, "gitt", rows, s)

    def test_discharge(self):
        rows = [dict(j_A_m2=j, Ueq_V=3.3, U_V=3.3-.001*j-.05138515824*np.arcsinh(j/30))
                for j in np.linspace(1, 120, 25)]
        r = fit("discharge", rows, settings("discharge"))
        np.testing.assert_allclose(list(r["fit_candidates"].values()), [.001, 15.], rtol=5.e-6)
        self.assertEqual(fit("discharge", rows[0:1]*5, settings("discharge"))["status"], "needs_review")

    def test_alignment(self):
        a,b = observations("prediction"), observations("reference")
        r = compare(a, b, settings("compare"))
        self.assertTrue(r["passed"])
        self.assertAlmostEqual(r["rmse"], np.sqrt(.0015/4), places=11)
        self.assertRaises(ValueError, compare, a[:-1], b, settings("compare"))
        self.assertRaises(ValueError, compare, a, b+b[:1], settings("compare"))
        self.assertFalse(compare(a, b, dict(settings("compare"), max_abs=.001))["passed"])

    def test_cli(self):
        out = StringIO()
        with redirect_stdout(out):
            rc = main(["fit", "eis", str(D/"eis.csv"), str(D/"eis.json"),
                       "--holdout", str(D/"eis_holdout.csv")])
        self.assertEqual(rc, 0)
        self.assertIn("holdout", json.loads(out.getvalue())["inputs_sha256"])
        with redirect_stderr(StringIO()):
            self.assertEqual(main(["fit", "eis", str(D/"eis.csv"), str(D/"design.json")]), 2)


class Design(unittest.TestCase):
    def test_jansen(self):
        spec = settings("jansen")
        rows = run_design(spec, lambda p: dict(response=p['x']+2*p['y'], cost=p['x']**2+p['y']**2))
        r = sensitivity(spec, rows)
        self.assertEqual(r["n_evaluations"], 2048)
        f = r["summary"]["response"]
        for k, expected in zip(("x", "y"), (.2,.8)):
            self.assertAlmostEqual(f["indices"][k]["S1"], expected, delta=.01)
            self.assertAlmostEqual(f["indices"][k]["ST"], expected, delta=.01)
        self.assertAlmostEqual(f["sd"], np.sqrt(5/12), delta=.01)
        self.assertRaises(ValueError, sensitivity, spec, rows[::-1])
        self.assertRaises(ValueError, design, dict(spec, n=100))
        self.assertRaises(ValueError, sensitivity, spec, [dict(r, cost=1.) for r in rows])

    def test_suggest(self):
        spec, rows = settings("design"), observations("observed")
        r = optimize(spec, rows)
        self.assertTrue(all(0 <= z <= 1 for z in r["next_design_only"].values()))
        self.assertEqual(r["next_design_only"], optimize(spec, rows)["next_design_only"])
        self.assertRaises(ValueError, optimize, spec, rows+rows[:1])
        self.assertIn(1, r["pareto_rows_1based"])
        self.assertNotIn(4, r["pareto_rows_1based"])
        self.assertIn(9, r["pareto_rows_1based"])

    def test_batch_approval(self):
        class Engine:
            calls = 0

            def validate(self, cfg):
                return [] if cfg["approval"] == self.digest(cfg) else ["invalid"]

            def digest(self, cfg):
                return str(cfg["params"])

            def run(self, cfg):
                self.calls += 1
                return dict(checks={"valid": True}, metrics=dict(response=cfg["params"]["x"], cost=1))
        engine = Engine()
        p = dict(x=.1, y=.2)
        cfg = dict(model="example", params=p, sources=dict(x="test", y="test"),
                   mode="study", approval=str(p))
        spec = settings("design")
        r = evaluate(cfg, spec, plan=True, engine=engine)
        code = r["design_digest"]
        self.assertRaises(ValueError, evaluate, cfg, spec, engine=engine)
        self.assertRaises(ValueError, evaluate, cfg, dict(spec, seed=10), approval=code, engine=engine)
        self.assertEqual(engine.calls, 0)
        self.assertEqual(len(evaluate(cfg, spec, approval=code, engine=engine)["points"]), 16)
        self.assertEqual(engine.calls, 16)
        self.assertEqual(cfg["params"]["x"], .1)


if __name__ == "__main__":
    unittest.main()
