# Self-contained demo: an 85%-efficient target assay against a 98%-efficient reference.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from qpcr import standard_curve, fold_ddct, fold_pfaffl

E_TARGET, E_REF = 0.85, 0.98
THRESHOLD = 1e10


def ct(n0, eff, rng, n=3, sd=0.12):
    return np.log(THRESHOLD / n0) / np.log(1 + eff) + rng.normal(0, sd, n)


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(8)
    dil = np.repeat(np.arange(2, 7), 3).astype(float)
    curves = {}
    for name, eff in [("target", E_TARGET), ("reference", E_REF)]:
        cts = np.concatenate([ct(10 ** d, eff, rng, n=3) for d in np.arange(2, 7)])
        curves[name] = (cts, standard_curve(dil, cts))

    rows = []
    for true_fold in (2, 4, 8, 16, 32):
        for rep in range(20):
            t_ctrl, t_treat = ct(1e4, E_TARGET, rng), ct(1e4 * true_fold, E_TARGET, rng)
            r_ctrl, r_treat = ct(1e5, E_REF, rng), ct(1e5, E_REF, rng)
            rows.append({"true_fold": true_fold, "replicate": rep,
                         "ddct": fold_ddct(t_treat, r_treat, t_ctrl, r_ctrl),
                         "pfaffl": fold_pfaffl(t_treat, r_treat, t_ctrl, r_ctrl,
                                               curves["target"][1]["efficiency"], curves["reference"][1]["efficiency"])})
    df = pd.DataFrame(rows)
    table = df.groupby("true_fold")[["ddct", "pfaffl"]].median().round(2).reset_index()
    table["ddct_overestimate_pct"] = (100 * (table["ddct"] / table["true_fold"] - 1)).round(0)
    table.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    for (name, (cts, fit)), c in zip(curves.items(), ["#c0504d", "#1f77b4"]):
        axes[0].scatter(dil, cts, color=c, s=18)
        x = np.linspace(2, 6, 10)
        axes[0].plot(x, fit["slope"] * x + fit["intercept"], color=c,
                     label=f"{name}: slope {fit['slope']:.2f}, E = {100 * fit['efficiency']:.0f}%, R2 = {fit['r2']:.3f}")
    axes[0].set_xlabel("log10 input copies")
    axes[0].set_ylabel("Ct")
    axes[0].set_title("Standard curves reveal efficiency")
    axes[0].legend(fontsize=8)

    x = np.arange(len(table))
    axes[1].bar(x - 0.2, table["ddct"], 0.4, label="2^-ddCt (assumes E = 100%)", color="#c0504d")
    axes[1].bar(x + 0.2, table["pfaffl"], 0.4, label="Pfaffl (measured E)", color="#2a7f62")
    axes[1].scatter(x, table["true_fold"], color="k", marker="_", s=600, zorder=3, label="true fold change")
    axes[1].set_xticks(x, [f"{f}x" for f in table["true_fold"]])
    axes[1].set_yscale("log", base=2)
    axes[1].set_xlabel("true fold change")
    axes[1].set_ylabel("estimated fold change (median of 20)")
    axes[1].set_title("The error grows with the fold change")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=120)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
