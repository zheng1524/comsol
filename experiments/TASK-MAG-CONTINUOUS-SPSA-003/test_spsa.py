"""Controller invariants using algebraic inputs only. No COMSOL or motion data."""
import json
import math
from unittest import TestCase, main
from unittest.mock import patch

import spsa


def run(pairs=(), method="A", **kw):
    return spsa.replay(pairs, kw.pop("scale", 1.), kw.pop("threshold", .001),
                       kw.pop("feasible", lambda z: True), method=method, **kw)


def aligned(i, start=0, end=12, a=.01):
    """Synthetic paired scalar inputs deliberately correlated with column i."""
    return [(a*r["signs"][i], -a*r["signs"][i])
            for r in spsa.scenarios()["train"]["23"][start:end]]


class Controller(TestCase):
    def test_manifest(self):
        m = spsa.scenarios()
        self.assertEqual(m, spsa.generate())
        seen = {tuple(xi) for cat in ("holdout", "common") for xi in m[cat].values()}
        self.assertEqual(len(seen), 6)
        for rows in m["train"].values():
            for r in rows:
                self.assertEqual(len(r["signs"]), 9)
                self.assertTrue(set(r["signs"]) <= {-1, 1})
                self.assertNotIn(tuple(r["xi"]), seen)
                seen.add(tuple(r["xi"]))
            for start in (0, 12):
                for j, (lo, hi) in enumerate(((.2, .5), (.85, 1.15), (.85, 1.15), (.9, 1.1))):
                    bins = [int(12*(r["xi"][j]-lo)/(hi-lo)) for r in rows[start:start+12]]
                    self.assertEqual(sorted(bins), list(range(12)))

    def test_same_stream_different_masks(self):
        rows = {m: run([(None, None)]*24, m, rounds=24)["updates"] for m in "AFDNC"}
        train = spsa.scenarios()["train"]["23"]
        for method, trace in rows.items():
            for r, plan in zip(trace, train):
                self.assertEqual(r["xi"], [.35, 1, 1, 1] if method == "N" else plan["xi"])
                self.assertEqual(r["delta"], [v if i in r["probe"] else 0
                                              for i, v in enumerate(plan["signs"])])
                self.assertEqual(len(r["active"]), 9 if method == "D" or
                                 (method == "F" and r["t"] >= 10) else 6)
                self.assertEqual(r["after"], [0.]*9)
        for method in ("A", "N", "F"):
            self.assertEqual([len(r["probe"]) for r in rows[method][:9]], [6, 6]+[9]*6+[6])
        self.assertEqual(rows["A"][8]["action"], "no_candidate")

    def test_negative_scores_and_swap(self):
        a = run([(-.01, -.03)], scale=.1)
        m = spsa.scenarios()
        r = m["train"]["23"][0]
        r["signs"] = [-v for v in r["signs"]]
        with patch("spsa.scenarios", return_value=m):
            b = run([(-.03, -.01)], scale=.1)
        self.assertEqual(a["center"], b["center"])
        self.assertEqual(a["updates"][0]["plus"], b["updates"][0]["minus"])
        for i, d in enumerate([1, -1, -1, 1, 1, 1, 0, 0, 0]):
            self.assertAlmostEqual(a["center"][i], .04*(.02/.1)/.16*d)
        self.assertTrue(run([(.0001, 0)])["updates"][0]["weak"])
        self.assertNotEqual(run([(.0001, 0)])["center"], [0.]*9)

    def test_failures_consume_pairs(self):
        for bad in (None, math.nan, math.inf):
            r = run([(0., bad), (bad, -.01)])
            self.assertEqual(r["center"], [0.]*9)
            self.assertEqual(r["next"]["t"], 3)
            self.assertTrue(all(s["reason"] == "invalid_pair" for s in r["updates"]))
            json.dumps(r, allow_nan=False)
        exact = lambda z: z[0] == 0
        r = run([(None, None)], feasible=exact)["updates"][0]
        self.assertEqual((r["plus"], r["minus"], r["c"]), (None, None, 0.))
        self.assertEqual(r["reason"], "geometry_rejected")
        with self.assertRaises(ValueError):
            run([(0., 0.)], feasible=exact)

    def test_actual_radius_and_uniform_backoff(self):
        allowed = lambda z: z[0] <= .03
        r = run([(.002, 0)], feasible=allowed, scale=.1)["updates"][0]
        self.assertEqual((r["c"], r["rejected_radii"]), (.02, 2))
        self.assertEqual((r["plus"][0], r["minus"][0]), (.02, -.02))
        self.assertAlmostEqual(r["after"][0], .02)
        r = run([(.1, 0)], feasible=allowed, scale=.1)["updates"][0]
        self.assertEqual(r["rejected_steps"], 2)
        self.assertEqual(r["after"], [.025 * d for d in r["delta"]])
        edge = run([(1, 0)], z0=[.991]+[0]*5)
        self.assertLess(edge["center"][0], 1 - .08/(2**.101)/16)
        self.assertIsNotNone(edge["next"]["plus"])

    def test_screen_then_confirm(self):
        r = run(aligned(6), "A")
        rows = r["updates"]
        self.assertTrue(all(s["after"][6:] == [0.]*3 for s in rows[:9]))
        for s in rows[2:8]:
            self.assertEqual(len({abs(x) for x in s["gradient"]}), 1)
        self.assertEqual(rows[8]["active"], [])
        self.assertEqual(rows[8]["probe"], [6])
        self.assertEqual(rows[8]["after"], rows[7]["after"])
        self.assertEqual(rows[8]["released"], [6])
        self.assertEqual(rows[9]["active"], list(range(7)))
        self.assertGreater(r["center"][6], 0)
        self.assertEqual(r["center"][7:], [0., 0.])
        self.assertIsNone(r["next"])
        self.assertIn("aliased", rows[8]["evidence"]["stats"][2]["reject"])

    def test_failed_confirmation(self):
        p = aligned(6)
        for pair, reason in ((p[8][::-1], "reversed_confirmation"),
                             ((None, .1), "invalid_pair"),
                             ((0., 0.), "weak_confirmation")):
            r = run(p[:8]+[pair], "N")
            self.assertEqual(r["updates"][-1]["reason"], reason)
            self.assertEqual(len(r["next"]["active"]), 6)
        r = run(p[:5]+[(None, None)]*3)["next"]
        self.assertEqual(r["action"], "no_candidate")
        self.assertTrue(all("insufficient_pairs" in x["reject"] for x in r["evidence"]["stats"]))

    def test_resume_and_second_block(self):
        p = aligned(6)+aligned(7, 12, 24)
        all_rows = run(p, rounds=24)["updates"]
        self.assertEqual(all_rows[20]["released"], [7])
        self.assertEqual(len(all_rows[21]["opened"]), 8)
        for i in (1, 5, 8, 9, 12, 20, 21):
            partial = run(p[:i], rounds=24)
            self.assertEqual(partial["updates"], all_rows[:i])
            self.assertEqual(partial["center"], all_rows[i]["z"])
            for k, v in partial["next"].items():
                self.assertEqual(all_rows[i][k], v)

    def test_configuration_guards(self):
        for kw in ({"scale": 0}, {"threshold": -1}, {"z0": [0.]*8+[.001]},
                   {"z0": [2.]*6}, {"rounds": 25}, {"method": "B"}):
            with self.assertRaises(ValueError):
                run(**kw)


if __name__ == "__main__":
    main()
