#!/usr/bin/env python3
import csv, json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES, FIG = os.path.join(ROOT, "results"), os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)
S = json.load(open(os.path.join(RES, "summary.json")))
M = math.factorial(52)
plt.rcParams.update({"font.size": 9, "figure.dpi": 200})

# Fig 1: collision probability against number of uniform orders
Ns = [10**(6 + 0.25 * i) for i in range(121)]
ps = [1 - math.exp(-min(N * (N - 1) / (2 * M), 700)) for N in Ns]
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.plot([math.log10(N) for N in Ns], [max(p, 1e-45) for p in ps], lw=1.6)
for s in S["scenarios"]:
    ax.plot(math.log10(s["N"]), max(s["p_any"], 1e-45), "o", ms=4)
    ax.annotate(s["name"].split()[0], (math.log10(s["N"]), max(s["p_any"], 1e-45)),
                textcoords="offset points", xytext=(3, 3), fontsize=7)
ax.axhline(0.5, color="grey", lw=0.8, ls="--")
ax.set_yscale("log"); ax.set_ylim(1e-45, 2)
ax.set_xlabel(r"$\log_{10}$ of uniform final orders $N$")
ax.set_ylabel("P(any exact collision)")
ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig_collision.pdf")); plt.close(fig)

rows = list(csv.DictReader(open(os.path.join(RES, "riffle.csv"))))
k = [int(r["k"]) for r in rows[:13]]
tv = [float(r["tv"]) for r in rows[:13]]
coll = [float(r["collision_per_pair"]) for r in rows[:13]]
ent = [float(r["entropy_bits"]) for r in rows[:13]]

# Fig 2: predictability against exact-repeat risk
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.plot(k, tv, "o-", lw=1.6, label="total variation to uniform")
ax.axhline(0.5, color="grey", lw=0.8, ls="--")
ax.set_xlabel("riffle shuffles from a common known start")
ax.set_ylabel("total variation distance")
ax2 = ax.twinx()
ax2.plot(k, [math.log10(c) for c in coll], "s--", color="tab:red", lw=1.4,
         label=r"$\log_{10}$ collision per pair")
ax2.set_ylabel(r"$\log_{10}$ exact collision probability per pair", color="tab:red")
ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig_gate.pdf")); plt.close(fig)

# Fig 3: entropy approach to the uniform ceiling
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.plot(k, ent, "o-", lw=1.6)
ax.axhline(S["bits"], color="grey", lw=0.8, ls="--",
           label=r"$\log_2(52!)$")
ax.set_xlabel("riffle shuffles from a common known start")
ax.set_ylabel("entropy of final order (bits)")
ax.legend(fontsize=7); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig_entropy.pdf")); plt.close(fig)

# Fig 4: partial agreement is not unique long before the full order is
prows = list(csv.DictReader(open(os.path.join(RES, "partial.csv"))))
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.plot([int(r["m_first_cards"]) for r in prows],
        [max(float(r["expected_pairs_among_1e12"]), 1e-12) for r in prows],
        "o-", lw=1.6)
ax.axhline(1, color="grey", lw=0.8, ls="--")
ax.set_yscale("log")
ax.set_xlabel("first cards agreeing in exact order")
ax.set_ylabel(r"expected agreeing pairs among $10^{12}$ orders")
ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig_partial.pdf")); plt.close(fig)
print("figures done")
