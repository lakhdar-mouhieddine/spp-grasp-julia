#!/usr/bin/env python3
# fait les figures et les tableaux latex du rapport a partir des csv de res/
# lancer depuis BouguerraEI : python3 src/graphiques.py
# -> doc/figures/*.pdf et doc/tables/*.tex
# (les algos sont tous en julia, ici c'est juste pour les graphiques)
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "res")
FIG = os.path.join(ROOT, "doc", "figures")
TAB = os.path.join(ROOT, "doc", "tables")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3,
                     "axes.spines.top": False, "axes.spines.right": False})

def short(f):
    return f.replace("pb_", "").replace(".dat", "")

def rd(name):
    p = os.path.join(RES, name)
    return pd.read_csv(p, sep=";") if os.path.exists(p) else None

def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name))
    plt.close(fig)

# ---------------------------------------------------------------- EI1
# meilleure valeur connue par instance = max du MIP et de tous les runs GRASP
best_known = {}
for name in ("EI2_base_runs.csv", "EI2_reactive_runs.csv", "EI2_base_fin_runs.csv",
             "EI2_reactive_fin_runs.csv", "EI2_alpha.csv"):
    d = rd(name)
    if d is None:
        continue
    col = "zbest" if "zbest" in d.columns else d.columns[-1]
    for inst, v in d.groupby("instance")[col].max().items():
        best_known[inst] = max(best_known.get(inst, 0), int(v))
# optimums prouves dans l'article de Delorme et al. 2004 (tableau 1, Rnd 1 et Rnd 9)
OPT_LITT = {"pb_1000rnd0100.dat": 67, "pb_2000rnd0100.dat": 40}
ei1 = rd("EI1_resultats.csv")
zref = {}
if ei1 is not None:
    for _, r in ei1.iterrows():
        zref[r.instance] = OPT_LITT.get(r.instance, max(int(r.zMIP), best_known.get(r.instance, 0)))
    lines = []
    for _, r in ei1.iterrows():
        opt = str(r.statutMIP) == "OPTIMAL"
        ref = zref[r.instance]
        if r.zMIP < 0:
            zmip, borne = "--", "--"
        else:
            zmip = f"{r.zMIP}" if opt else f"{r.zMIP}$^\\dagger$"
            borne = f"{r.borneMIP}"
        mark = "" if r.zMIP == ref else "$^\\ddagger$"
        g0 = 100 * (ref - r.zConstr) / ref
        g1 = 100 * (ref - r.zLS) / ref
        tmip = f"{r.tMIP:.2f}" if opt else f"$>${600}"
        lines.append(f"{short(r.instance)} & {r.zConstr} & {g0:.1f}{mark} & {r.zLS} & {g1:.1f}{mark} & "
                     f"{1000*r.tLS:.2f} & {zmip} & {borne} & {tmip} \\\\")
    with open(os.path.join(TAB, "ei1_resultats.tex"), "w") as f:
        f.write("\n".join(lines) + "\n\\bottomrule\n")

    fig, ax = plt.subplots(figsize=(7, 3))
    x = range(len(ei1))
    refs = [zref[i] for i in ei1.instance]
    ax.bar([i - 0.2 for i in x], [100 * a / b for a, b in zip(ei1.zConstr, refs)], 0.4,
           label="construction $x_0$", color="#e07b54")
    ax.bar([i + 0.2 for i in x], [100 * a / b for a, b in zip(ei1.zLS, refs)], 0.4,
           label="après descente", color="#3b75af")
    ax.axhline(100, color="k", lw=0.8, ls="--")
    ax.set_xticks(list(x)); ax.set_xticklabels([short(f) for f in ei1.instance], rotation=40, ha="right")
    ax.set_ylabel("$\\hat z / z_{ref}$ (%)"); ax.set_ylim(50, 102)
    ax.legend(loc="lower left", fontsize=8)
    save(fig, "ei1_qualite.pdf")

# ---------------------------------------------------------------- alpha
al = rd("EI2_alpha.csv")
if al is not None:
    g = al.groupby(["instance", "alpha"]).agg(zb=("zbest", "mean"), zls=("zLSMoy", "mean"),
                                               zc=("zConstrMoy", "mean"), it=("nbIter", "mean")).reset_index()
    fig, axs = plt.subplots(1, 2, figsize=(8, 3.2))
    for inst in al.instance.unique():
        d = g[g.instance == inst]
        ref = zref.get(inst, d.zb.max())
        axs[0].plot(d.alpha, 100 * d.zb / ref, marker="o", ms=3, lw=1, label=short(inst))
        axs[1].plot(d.alpha, 100 * d.zls / ref, marker="o", ms=3, lw=1)
    axs[0].set_title("meilleure solution $\\hat z$ (budget 5 s)")
    axs[1].set_title("qualité moyenne après descente")
    for a in axs:
        a.set_xlabel("$\\alpha$"); a.set_ylabel("% de $z_{ref}$")
    axs[0].legend(fontsize=6, ncol=2)
    save(fig, "ei2_alpha.pdf")
    # tableau : zbest moyen par alpha et instance
    piv = g.pivot(index="instance", columns="alpha", values="zb").reindex(al.instance.unique())
    with open(os.path.join(TAB, "ei2_alpha.tex"), "w") as f:
        f.write("instance & " + " & ".join(f"{a:g}" for a in piv.columns) + " \\\\ \\hline\n")
        for inst, row in piv.iterrows():
            m = row.max()
            cells = [f"\\textbf{{{v:.1f}}}" if abs(v - m) < 1e-9 else f"{v:.1f}" for v in row]
            f.write(short(inst) + " & " + " & ".join(cells) + " \\\\\n")
        f.write("\\bottomrule\n")

# ---------------------------------------------------------------- EI2 runs
runs = {v: rd(f"EI2_{v}_runs.csv") for v in ("base", "reactive")}
tcols = None
for v, d in runs.items():
    if d is not None:
        tcols = [c for c in d.columns if c.startswith("t")]
if tcols:
    insts = next(d for d in runs.values() if d is not None).instance.unique()
    nr = (len(insts) + 3) // 4
    fig, axs = plt.subplots(nr, 4, figsize=(10, 2.3 * nr))
    T = [int(c[1:]) for c in tcols]
    for k in range(len(insts), nr * 4):
        axs[k // 4][k % 4].axis("off")
    for k, inst in enumerate(insts):
        ax = axs[k // 4][k % 4]
        for v, col, off in (("base", "#e07b54", -0.6), ("reactive", "#3b75af", 0.6)):
            d = runs[v]
            if d is None:
                continue
            s = d[d.instance == inst][tcols]
            ax.errorbar([t + off for t in T], s.mean(), yerr=[s.mean() - s.min(), s.max() - s.mean()],
                        marker="o", ms=3, lw=1, capsize=2, color=col,
                        label="GRASP" if v == "base" else "ReactiveGRASP")
        if inst in zref:
            ax.axhline(zref[inst], color="k", ls="--", lw=0.8)
        ax.set_title(short(inst), fontsize=8); ax.set_xticks(T)
        ax.tick_params(labelsize=7)
    axs[0][0].legend(fontsize=6)
    fig.supxlabel("temps (s)"); fig.supylabel("$\\hat z$ (min / moy / max sur 10 runs)")
    save(fig, "ei2_convergence.pdf")

    # tableau final
    lines = []
    for inst in insts:
        cells = [short(inst), str(zref.get(inst, "-"))]
        for v in ("base", "reactive"):
            d = runs[v]
            if d is None:
                cells += ["-"] * 4; continue
            s = d[d.instance == inst][tcols[-1]]
            it = d[d.instance == inst].nbIter.mean()
            cells += [f"{s.min()}", f"{s.max()}", f"{s.mean():.1f}", f"{it/1000:.0f}k"]
        lines.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "ei2_final.tex"), "w") as f:
        f.write("\n".join(lines) + "\n\\bottomrule\n")

# trajectoire d'un run (examen d'un run)
for v in ("base", "reactive"):
    tr = rd(f"EI2_{v}_trace_pb_500rnd0100.csv")
    if tr is None:
        continue
    pass
    fig, ax = plt.subplots(figsize=(6, 3))
    ax.vlines(tr.iter, tr.zConstr, tr.zLS, lw=0.4, color="grey")
    ax.plot(tr.iter, tr.zConstr, ".", ms=1.5, color="#e07b54", label="solutions construites")
    ax.plot(tr.iter, tr.zLS, "^", ms=2, color="#3b75af", label="après descente")
    ax.plot(tr.iter, tr.zBest, "-", lw=1.5, color="green", label="meilleure solution")
    ax.set_xlabel("itération (échantillonnée)"); ax.set_ylabel("$z(x)$")
    ax.legend(fontsize=7, loc="lower right")
    save(fig, f"ei2_run_{v}.pdf")

# probabilites de ReactiveGRASP
for inst in ("pb_500rnd0100", "pb_200rnd0400"):
    p = rd(f"EI2_reactive_probas_{inst}.csv")
    if p is None:
        continue
    al_cols = [c for c in p.columns if c != "maj"]
    p = p.iloc[:: max(1, len(p) // 40)]
    fig, ax = plt.subplots(figsize=(7, 3))
    bottom = [0.0] * len(p)
    cmap = plt.get_cmap("tab10")
    for k, c in enumerate(al_cols):
        ax.bar(range(len(p)), p[c], bottom=bottom, width=0.9, color=cmap(k % 10), label=f"$\\alpha$={c}")
        bottom = [b + v for b, v in zip(bottom, p[c])]
    ax.set_xlabel("mise à jour des probabilités (échantillonnées)"); ax.set_ylabel("probabilité")
    ax.set_ylim(0, 1); ax.legend(fontsize=6, ncol=len(al_cols), loc="lower center", bbox_to_anchor=(0.5, 1.0))
    save(fig, f"ei2_probas_{inst}.pdf")

# alpha appris : probabilites finales moyennes
ra = rd("EI2_reactive_alpha.csv")
if ra is not None:
    g = ra.groupby(["instance", "alpha"]).probaFinale.mean().reset_index()
    piv = g.pivot(index="instance", columns="alpha", values="probaFinale").reindex(ra.instance.unique())
    with open(os.path.join(TAB, "ei2_reactive_alpha.tex"), "w") as f:
        f.write("instance & " + " & ".join(f"{a:g}" for a in piv.columns) + " \\\\ \\hline\n")
        for inst, row in piv.iterrows():
            m = row.max()
            cells = [f"\\textbf{{{v:.2f}}}" if abs(v - m) < 1e-9 else f"{v:.2f}" for v in row]
            f.write(short(inst) + " & " + " & ".join(cells) + " \\\\\n")
        f.write("\\bottomrule\n")

# ---------------------------------------------------------------- EI2 grain fin
fin = {v: rd(f"EI2_{v}_fin_runs.csv") for v in ("base", "reactive")}
if all(d is not None for d in fin.values()):
    fcols = [c for c in fin["base"].columns if c.startswith("t")]
    T = [float(c[1:]) for c in fcols]
    insts = fin["base"].instance.unique()
    nr = (len(insts) + 3) // 4
    fig, axs = plt.subplots(nr, 4, figsize=(10, 2.3 * nr))
    for k in range(len(insts), nr * 4):
        axs[k // 4][k % 4].axis("off")
    for k, inst in enumerate(insts):
        ax = axs[k // 4][k % 4]
        ref = zref.get(inst, best_known.get(inst))
        for v, col in (("base", "#e07b54"), ("reactive", "#3b75af")):
            d = fin[v][fin[v].instance == inst][fcols]
            ax.plot(T, 100 * d.mean() / ref, marker="o", ms=3, lw=1, color=col,
                    label="GRASP $\\alpha$=0.3" if v == "base" else "ReactiveGRASP")
            ax.fill_between(T, 100 * d.min() / ref, 100 * d.max() / ref, color=col, alpha=0.15)
        ax.set_xscale("log"); ax.set_title(short(inst), fontsize=8); ax.tick_params(labelsize=7)
    axs[0][0].legend(fontsize=6)
    fig.supxlabel("temps (s, échelle log)"); fig.supylabel("$\\hat z_{moy}$ en % de $z_{ref}$ (zone : min--max)")
    save(fig, "ei2_fin.pdf")
    sel = [c for c in fcols if float(c[1:]) in (0.05, 0.2, 1.0, 5.0)]
    lines = []
    for inst in insts:
        cells = [short(inst), str(zref.get(inst, best_known.get(inst)))]
        for c in sel:
            for v in ("base", "reactive"):
                d = fin[v][fin[v].instance == inst][c]
                cells.append(f"{d.mean():.1f}")
        lines.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "ei2_fin.tex"), "w") as f:
        f.write("\n".join(lines) + "\n\\bottomrule\n")

# ---------------------------------------------------------------- taux de succes
r60 = {v: rd(f"EI2_{v}_runs.csv") for v in ("base", "reactive")}
if all(d is not None for d in r60.values()) and all(d is not None for d in fin.values()):
    last = [c for c in r60["base"].columns if c.startswith("t")][-1]
    lines = []
    for inst in r60["base"].instance.unique():
        ref = zref.get(inst, best_known.get(inst))
        cells = [short(inst), str(ref)]
        for d, c in ((fin["base"], "t0.2"), (fin["reactive"], "t0.2"), (fin["base"], "t1"),
                     (fin["reactive"], "t1"), (r60["base"], last), (r60["reactive"], last)):
            x = d[d.instance == inst][c]
            cells.append(f"{int((x >= ref).sum())}/{len(x)}")
        lines.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "ei2_succes.tex"), "w") as f:
        f.write("\n".join(lines) + "\n\\bottomrule\n")

# ---------------------------------------------------------------- parametres ReactiveGRASP
rp = rd("EI2_reactive_params.csv")
if rp is not None:
    g = rp.groupby(["instance", "Nalpha", "delta"])[["z1", "z5"]].mean().reset_index()
    confs = [(n, d) for n in sorted(rp.Nalpha.unique()) for d in sorted(rp.delta.unique())]
    lines = []
    for inst in rp.instance.unique():
        vals = {(r.Nalpha, r.delta): (r.z1, r.z5) for _, r in g[g.instance == inst].iterrows()}
        best5 = max(v[1] for v in vals.values())
        cells = [short(inst)]
        for c in confs:
            z1, z5 = vals[c]
            s5 = f"\\textbf{{{z5:.1f}}}" if abs(z5 - best5) < 1e-9 else f"{z5:.1f}"
            cells.append(f"{z1:.1f} / {s5}")
        lines.append(" & ".join(cells) + " \\\\")
    with open(os.path.join(TAB, "ei2_reactive_params.tex"), "w") as f:
        f.write("\n".join(lines) + "\n\\bottomrule\n")

print("figures ->", FIG, "| tableaux ->", TAB)
