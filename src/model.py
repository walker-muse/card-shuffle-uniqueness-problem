#!/usr/bin/env python3
"""Exact collision arithmetic for shuffled 52-card decks.

Three estimands are kept separate throughout:
  A. any exact collision among N independent uniform final orders;
  B. the next uniform order repeating one of N earlier orders;
  C. exact collision between two decks given k riffle shuffles from a
     common known starting order (Gilbert-Shannon-Reeds model).
"""
import csv, json, math, os, random
from math import comb, factorial, log2, log10, sqrt, exp, log

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)
n = 52
M = factorial(n)

def sci(x, sig=3):
    if x == 0:
        return "0"
    e = math.floor(log10(abs(x)))
    m = x / 10**e
    if abs(e) < 4 and sig >= 3:
        return f"{x:.{sig}g}"
    return f"{m:.{sig-1}f}\\times10^{{{e}}}"

def plain_sci(x, sig=3):
    e = math.floor(log10(abs(x))); m = x / 10**e
    return f"{m:.{sig-1}f}e{e}"

# Eulerian numbers: A[r-1] = permutations of 52 with r rising sequences
A = [1]
for nn in range(2, n + 1):
    A = [(nn - i) * (A[i - 1] if i > 0 else 0) + (i + 1) * (A[i] if i < len(A) else 0)
         for i in range(nn)]
assert sum(A) == M

def riffle(k):
    a = 2**k
    rows = []
    for r in range(1, n + 1):
        p = comb(a + n - r, n) / a**n if r <= a else 0.0
        rows.append((r, A[r - 1], p))
    total = sum(c * p for _, c, p in rows)
    tv = 0.5 * sum(c * abs(p - 1 / M) for _, c, p in rows)
    coll = sum(c * p * p for _, c, p in rows)
    mean_r = sum(r * c * p for r, c, p in rows)
    ent = -sum(c * p * log2(p) for _, c, p in rows if p > 0)
    return dict(k=k, total=total, tv=tv, coll=coll, eff=1 / coll,
                mean_r=mean_r, entropy=ent, max_p=max(p for _, _, p in rows))

riff = [riffle(k) for k in range(0, 16)]

def coll_prob(N, space=M):
    # 1 - exp(-N(N-1)/(2 space)); exact product is indistinguishable here
    lam = N * (N - 1) / (2 * space)
    return -math.expm1(-lam) if lam < 700 else 1.0

# Historical effort scenarios (labelled assumptions anchored to sourced inputs)
people_ever = 117e9          # PRB 2022 estimate, sourced
universe_yr = 13.8e9         # Planck age, sourced
sec_per_yr = 365.25 * 86400
scenarios = [
    ("Deck production stress", 7.5e9 * 100 * 1000,
     "largest published deck rate, 100 years, 1000 orders per deck"),
    ("Generous lifetime", people_ever * 1e4,
     "every person ever born, 10000 orders each"),
    ("Absurd physical", people_ever * universe_yr * sec_per_yr,
     "every person ever born, one order per second for the age of the universe"),
]
scen_rows = []
for name, N, note in scenarios:
    scen_rows.append(dict(name=name, N=N, note=note,
                          p_any=coll_prob(N), p_next=N / M))

N50 = sqrt(2 * log(2) * M)
# exact-ish N50 by solving log no-collision with the pair approximation is
# accurate to far below the printed precision at this scale.

# Partial orders: two uniform decks agree on the first m cards in order
partial = []
for m in range(1, 16):
    perm = 1
    for i in range(m):
        perm *= (n - i)
    partial.append(dict(m=m, p_pair=1 / perm,
                        exp_pairs_1e12=(1e12 * (1e12 - 1) / 2) / perm))

# Mixture stress: fraction f of N orders are k-riffle from a common start
def f_threshold(N, k):
    # expected collisions among the bad subset = 1
    return sqrt(2 / riff[k]["coll"]) / N

# Forward GSR simulation, independent code path, for rising sequences at k=7
rng = random.Random(20261228)
def gsr_once(deck):
    cut = sum(1 for _ in deck if rng.random() < 0.5)
    left, right = deck[:cut], deck[cut:]
    out, i, j = [], 0, 0
    while i < len(left) or j < len(right):
        if j < len(right) and (i >= len(left) or
                rng.random() < (len(right) - j) / (len(left) - i + len(right) - j)):
            out.append(right[j]); j += 1
        else:
            out.append(left[i]); i += 1
    return out

def rising(deck):
    pos = {c: i for i, c in enumerate(deck)}
    return 1 + sum(1 for c in range(1, n) if pos[c + 1] < pos[c])

trials = 4000
sim_r7 = []
for _ in range(trials):
    d = list(range(1, n + 1))
    for _ in range(7):
        d = gsr_once(d)
    sim_r7.append(rising(d))
sim_mean_r7 = sum(sim_r7) / trials
sim_sd_r7 = sqrt(sum((x - sim_mean_r7) ** 2 for x in sim_r7) / (trials - 1))

# Small-deck birthday check: 10 cards, N at the predicted 50 percent point
small_n = 10
small_M = factorial(small_n)
small_N = round(sqrt(2 * log(2) * small_M))
small_pred = coll_prob(small_N, small_M)
# exact product form
small_exact = 1 - math.exp(sum(log(1 - i / small_M) for i in range(small_N)))
rng2 = random.Random(7)
hits = 0
small_trials = 4000
for _ in range(small_trials):
    seen = set()
    hit = False
    for _ in range(small_N):
        # uniform order encoded as a random permutation tuple is slow;
        # a uniform integer in [0, 10!) is the same sampling distribution
        v = rng2.randrange(small_M)
        if v in seen:
            hit = True
            break
        seen.add(v)
    hits += hit
small_sim = hits / small_trials

summary = dict(
    fact52=M, bits=log2(M), N50=N50,
    scenarios=scen_rows, riffle=riff, partial=partial,
    sim_mean_r7=sim_mean_r7, sim_sd_r7=sim_sd_r7, sim_trials=trials,
    small=dict(n=small_n, M=small_M, N=small_N, pred=small_pred,
               exact=small_exact, sim=small_sim, trials=small_trials),
    f_thresh_1riffle_1e12=f_threshold(1e12, 1),
    f_thresh_cut_1e12=sqrt(2 * 52) / 1e12,
    exp_coll_1e12_k1=(1e12 * (1e12 - 1) / 2) * riff[1]["coll"],
    exp_coll_1e12_k2=(1e12 * (1e12 - 1) / 2) * riff[2]["coll"],
    people_ever=people_ever,
    shuffles_per_person_ever_N50=N50 / people_ever,
    deck_rate_ratio=7.5 / 2.1,
)
# JSON cannot hold the 68-digit int losslessly in some readers; keep as string
summary["fact52"] = str(M)
json.dump(summary, open(os.path.join(RES, "summary.json"), "w"), indent=1)

with open(os.path.join(RES, "riffle.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["k", "tv", "mean_rising", "collision_per_pair",
                "effective_orders", "entropy_bits"])
    for r in riff:
        w.writerow([r["k"], r["tv"], r["mean_r"], r["coll"], r["eff"], r["entropy"]])

with open(os.path.join(RES, "scenarios.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["scenario", "orders_N", "p_any_collision", "p_next_repeats", "note"])
    for s in scen_rows:
        w.writerow([s["name"], s["N"], s["p_any"], s["p_next"], s["note"]])

with open(os.path.join(RES, "partial.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["m_first_cards", "p_pair_agree", "expected_pairs_among_1e12"])
    for p in partial:
        w.writerow([p["m"], p["p_pair"], p["exp_pairs_1e12"]])

# LaTeX tables generated from results
with open(os.path.join(RES, "riffle_table.tex"), "w") as f:
    f.write(r"\begin{tabular}{@{}lccccc@{}}\toprule" + "\n")
    f.write(r"$k$ & TV & Mean $r$ & Collision/pair & Effective orders & "
            r"\shortstack{Expected pairs\\among $10^{12}$}\\\midrule" + "\n")
    for r in riff[0:11]:
        expc = (1e12 * (1e12 - 1) / 2) * r["coll"]
        f.write(f"{r['k']} & {r['tv']:.3f} & {r['mean_r']:.2f} & "
                f"${sci(r['coll'],2)}$ & ${sci(r['eff'],2)}$ & ${sci(expc,2)}$ \\\\\n")
    f.write(r"\bottomrule\end{tabular}" + "\n")

with open(os.path.join(RES, "scenario_table.tex"), "w") as f:
    f.write(r"\begin{tabular}{@{}lccc@{}}\toprule" + "\n")
    f.write(r"Scenario & Orders $N$ & $P$(any collision) & $P$(next repeats)\\\midrule" + "\n")
    for s in scen_rows:
        f.write(f"{s['name']} & ${sci(s['N'],2)}$ & ${sci(s['p_any'],2)}$ & "
                f"${sci(s['p_next'],2)}$ \\\\\n")
    f.write(r"\bottomrule\end{tabular}" + "\n")

P = {}
P["fact52"] = sci(M, 3)
P["bits"] = f"{log2(M):.2f}"
P["n50"] = sci(N50, 3)
P["per_person_n50"] = sci(N50 / people_ever, 2)
for i, s in enumerate(scen_rows):
    P[f"scen{i}_n"] = sci(s["N"], 2)
    P[f"scen{i}_p"] = sci(s["p_any"], 2)
P["scen1_next"] = sci(scen_rows[1]["p_next"], 2)
P["absurd_p_1sf"] = sci(scen_rows[2]["p_any"], 1)
for k in [1, 3, 5, 6, 7, 8]:
    P[f"tv{k}"] = f"{riff[k]['tv']:.3f}"
for k in [1, 2, 3]:
    P[f"coll{k}"] = sci(riff[k]["coll"], 2)
for k in [1, 3]:
    P[f"eff{k}"] = sci(riff[k]["eff"], 2)
P["meanr1"] = f"{riff[1]['mean_r']:.2f}"
P["meanr7"] = f"{riff[7]['mean_r']:.2f}"
P["ent1"] = f"{riff[1]['entropy']:.2f}"
P["ent7"] = f"{riff[7]['entropy']:.2f}"
P["ent_deficit7"] = f"{log2(M) - riff[7]['entropy']:.2f}"
P["exp_coll_k1"] = sci(summary["exp_coll_1e12_k1"], 2)
P["exp_coll_k2"] = sci(summary["exp_coll_1e12_k2"], 2)
P["f_thresh_pct"] = f"{100*summary['f_thresh_1riffle_1e12']:.3f}"
P["f_thresh_cut"] = sci(summary["f_thresh_cut_1e12"], 2)
P["cut_coll"] = f"{1/52:.3f}"
P["sim_r7"] = f"{sim_mean_r7:.2f}"
P["sim_r7_se"] = f"{sim_sd_r7/sqrt(trials):.3f}"
P["exact_r7"] = f"{riff[7]['mean_r']:.2f}"
P["small_n_orders"] = f"{small_M:,}"
P["small_count"] = f"{small_N:,}"
P["small_pred"] = f"{small_pred:.3f}"
P["small_exact"] = f"{small_exact:.3f}"
P["small_sim"] = f"{small_sim:.3f}"
P["partial5_p"] = sci(partial[4]["p_pair"], 2)
P["partial5_pairs"] = sci(partial[4]["exp_pairs_1e12"], 2)
P["partial10_p"] = sci(partial[9]["p_pair"], 2)
P["partial10_pairs"] = sci(partial[9]["exp_pairs_1e12"], 2)
P["deck_ratio"] = f"{7.5/2.1:.1f}"
P["deck_coll_factor"] = f"{(7.5/2.1)**2:.0f}"
json.dump(P, open(os.path.join(RES, "placeholders.json"), "w"), indent=1)
print(json.dumps({k: summary[k] for k in
      ["bits", "N50", "sim_mean_r7", "f_thresh_1riffle_1e12"]}, indent=1))
print("scenarios", [(s["name"], s["N"], s["p_any"]) for s in scen_rows])
