# BouguerraEI — Métaheuristiques (M1 Informatique, Nantes Université, 2026-2027)

Solveur pour le **Set Packing Problem (SPP)** en Julia :
- **EI1** : heuristique de construction gloutonne + plus profonde descente (échanges 0-1, 1-1, 2-1, 1-2), comparaison avec la solution optimale (JuMP + HiGHS) ;
- **EI2** : GRASP (version de base) et ReactiveGRASP (version étendue, apprentissage de α).

Auteur : Lakhdar Bouguerra

## Organisation

```
BouguerraEI/
├── livrableEI1.jl      point d'entrée EI1
├── livrableEI2.jl      point d'entrée EI2
├── readme.md
├── src/                sources Julia (+ graphiques.py pour les figures du rapport)
│   ├── common.jl       charge tout ; liste des 10 instances (INSTANCES)
│   ├── instance.jl     lecture d'une instance (format OR-library)
│   ├── solution.jl     représentation d'une solution
│   ├── construction.jl construction gloutonne / gloutonne randomisée (RCL)
│   ├── localsearch.jl  plus profonde descente sur k-p échanges
│   ├── exact.jl        modèle JuMP, résolution HiGHS / GLPK
│   ├── grasp.jl        GRASP et ReactiveGRASP
│   └── experiments.jl  protocoles d'expérimentation (sorties CSV)
├── dat/                instances (collection Delorme, format OR-library)
├── res/                résultats CSV des expérimentations
└── doc/                compte rendu LaTeX (+ PDF), figures et tableaux
```

## Prérequis

Julia ≥ 1.9. Les paquets JuMP et HiGHS (ou GLPK) ne servent qu'à la résolution exacte : s'ils sont absents, le livrable se charge quand même (avertissement) et tout le reste fonctionne. HiGHS est utilisé s'il est installé, sinon GLPK.

```julia
using Pkg; Pkg.add(["JuMP", "HiGHS", "GLPK"])
```

Les autres paquets utilisés (Random, Statistics, Printf, LinearAlgebra) font partie de la bibliothèque standard.

## Utilisation

Décompresser l'archive, se placer dans le répertoire `BouguerraEI`, puis lancer Julia.

### EI1

```julia
include("livrableEI1.jl")
resoudreSPP("pb_100rnd0100.dat")                  # construction + descente
resoudreSPP("dat/didactic.dat"; exact=true)       # + solution optimale (HiGHS)
experimentationSPP()                              # 11 instances, MIP limité à 600 s chacune (~1 h 30)
experimentationSPP(exact=false)                   # heuristiques seules (quelques ms)
```

Le nom de fichier peut être donné tel quel (chemin) ou seul : il est alors cherché dans `dat/`.

### EI2

Charger EI2 dans une **nouvelle session** Julia : les deux livrables définissent chacun `resoudreSPP` et `experimentationSPP`.

```julia
include("livrableEI2.jl")
resoudreSPP("pb_500rnd0100.dat")                          # ReactiveGRASP, 60 s
resoudreSPP("pb_500rnd0100.dat"; variante=:base)          # GRASP, alpha = 0.3 par défaut
resoudreSPP("pb_500rnd0100.dat"; variante=:base, alpha=0.3, budget=10.0, seed=2)
experimentationSPP()                         # GRASP puis ReactiveGRASP : 11 instances x 10 runs x 60 s (~3 h 40)
experimentationSPP(budget=30.0, pas=5.0)     # budget réduit à 30 s par run
etudeAlphaSPP()                              # influence de alpha (7 valeurs x 3 runs x 5 s)
etudeReactiveSPP()                           # influence de Nalpha et delta (ReactiveGRASP)
```

Expérience à grain fin (vitesse de convergence, relevés de 0.05 s à 5 s), utilisée dans le rapport :

```julia
t = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
experimentEI2(variante=:base, alpha=0.3, budget=5.0, tcheck=t, tag="_fin")
experimentEI2(variante=:reactive, budget=5.0, tcheck=t, tag="_fin")
```

Paramètres de `resoudreSPP` (EI2) : `variante` (`:base` ou `:reactive`), `budget` (secondes), `alpha` (GRASP de base), `seed` (graine aléatoire, pour la reproductibilité).


### Figures du rapport

Les figures et tableaux LaTeX sont produits à partir des CSV de `res/` par un script Python (matplotlib, pandas) :

```
python3 src/graphiques.py      # -> doc/figures/*.pdf, doc/tables/*.tex
cd doc && pdflatex CR_type_EI.tex
```

### Contenu de `res/`

- `EI1_resultats.csv`, `exact_highs.csv`, `relaxation_lineaire.csv` : EI1 (heuristiques, MIP HiGHS 600 s, relaxation linéaire)
- `EI2_alpha.csv` : étude de α
- `EI2_reactive_params.csv` : étude de Nα et δ (ReactiveGRASP)
- `EI2_base_runs.csv`, `EI2_reactive_runs.csv`, `EI2_reactive_alpha.csv` : expérimentation principale (10 runs x 60 s, relevés toutes les 10 s)
- `EI2_*_fin_runs.csv` : expérience à grain fin (5 s, relevés de 0.05 s à 5 s)
- `EI2_*_trace_*.csv`, `EI2_reactive_probas_*.csv` : trajectoire et probabilités du run 1
- `archive_30s/` : première série de l'expérimentation principale à 30 s (non utilisée dans le rapport)
