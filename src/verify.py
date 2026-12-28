#!/usr/bin/env python3
"""Checker pass. Every check can fail the build."""
import json, math, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(ROOT, "results", "summary.json")))
M = math.factorial(52)
fails = []
def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)

check("52! exact", int(S["fact52"]) == M)
check("bits", abs(S["bits"] - math.log2(M)) < 1e-9)
# headline recomputed from inputs, not copied
for s in S["scenarios"]:
    lam = s["N"] * (s["N"] - 1) / (2 * M)
    check(f"scenario {s['name']}", abs(s["p_any"] - (-math.expm1(-lam))) < 1e-12 * max(1, lam))
    check(f"next {s['name']}", abs(s["p_next"] - s["N"] / M) < 1e-18)
check("N50 solves pair equation",
      abs(S["N50"] * (S["N50"] - 1) / (2 * M) - math.log(2)) < 1e-6)
# riffle distribution normalises and matches published TV table (3 dp)
published_tv = {5: 0.924, 6: 0.614, 7: 0.334, 8: 0.167, 9: 0.085, 10: 0.043}
for r in S["riffle"]:
    check(f"riffle k={r['k']} normalises", abs(r["total"] - 1) < 1e-9)
    if r["k"] in published_tv:
        check(f"TV k={r['k']} vs published",
              abs(r["tv"] - published_tv[r["k"]]) < 0.001,
              f"{r['tv']:.3f} vs {published_tv[r['k']]}")
check("collision falls with k",
      all(S["riffle"][i]["coll"] > S["riffle"][i + 1]["coll"] for i in range(1, 12)))
check("k=1 collision near 2^-52",
      abs(S["riffle"][1]["coll"] / 2**-52 - 1) < 0.01)
check("entropy ceiling", S["riffle"][15]["entropy"] <= S["bits"] + 1e-9)
# forward simulation agrees with exact rising-sequence mean within 4 SE
se = S["sim_sd_r7"] / math.sqrt(S["sim_trials"])
check("GSR simulation vs exact mean rising at k=7",
      abs(S["sim_mean_r7"] - S["riffle"][7]["mean_r"]) < 4 * se,
      f"sim {S['sim_mean_r7']:.2f} exact {S['riffle'][7]['mean_r']:.2f} se {se:.3f}")
# small-deck birthday: approximation, exact product and simulation agree
sm = S["small"]
check("small deck approx vs exact", abs(sm["pred"] - sm["exact"]) < 0.01)
check("small deck simulation", abs(sm["sim"] - sm["exact"]) < 0.02,
      f"sim {sm['sim']:.3f} exact {sm['exact']:.3f}")
# mixture threshold recomputed
check("mixture threshold",
      abs(S["f_thresh_1riffle_1e12"] -
          math.sqrt(2 / S["riffle"][1]["coll"]) / 1e12) < 1e-15)
if fails:
    print("FAILED:", fails); sys.exit(1)
print("all checks passed")
