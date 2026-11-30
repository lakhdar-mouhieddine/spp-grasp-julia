# fonctions pour lancer les experimentations (EI1 et EI2)
# tous les resultats vont dans res/ en csv (separateur ;)

using Printf, Statistics

_csv(path, header) = open(io -> println(io, header), path, "w")
_app(path, line)   = open(io -> println(io, line), path, "a")

# ---- EI1 : construction + descente (+ resolution exacte optionnelle)
# pour chaque instance : glouton + descente (z et temps), et le solveur MIP si exact=true
# resultats dans res/EI1_resultats.csv
function experimentEI1(; instances = INSTANCES, exact::Bool = true,
                       timeLimit::Float64 = 600.0, out = joinpath(RESDIR, "EI1_resultats.csv"))
    if exact && !(HAS_JUMP && (HAS_HIGHS || HAS_GLPK))
        @warn "solveur MIP indisponible : experimentation sans resolution exacte"
        exact = false
    end
    # premier appel pour compiler (sinon le temps de compilation fausse les mesures)
    w = loadSPP(joinpath(DATDIR, "didactic.dat")); s = construction(w); descente!(w, s)
    exact && resoudreExact(w)

    _csv(out, "instance;m;n;densite;zConstr;tConstr;zLS;tLS;zMIP;borneMIP;statutMIP;tMIP")
    @printf("%-20s %8s %8s %8s %10s %10s\n", "instance", "zConstr", "zLS", "zMIP", "tLS(s)", "tMIP(s)")
    for f in instances
        spp = loadSPP(resolvePath(f))
        tC = @elapsed s = construction(spp)
        zC = s.z
        tL = @elapsed descente!(spp, s)
        @assert checkSolution(spp, s)
        r = exact ? resoudreExact(spp; timeLimit = timeLimit) :
                    (z = -1, borne = -1, statut = "non_calcule", temps = 0.0)
        _app(out, join([f, spp.m, spp.n, round(densite(spp), digits = 2), zC, tC,
                        s.z, tC + tL, r.z, r.borne, r.statut, round(r.temps, digits = 3)], ";"))
        @printf("%-20s %8d %8d %8d %10.5f %10.2f\n", f, zC, s.z, r.z, tC + tL, r.temps)
    end
    println("-> resultats dans ", out)
end

# ---- EI2 : etude de l'influence de alpha (GRASP de base)
# GRASP de base avec plusieurs alpha, quelques runs courts par alpha
# resultats dans res/EI2_alpha.csv
function etudeAlpha(; instances = INSTANCES,
                    alphas = [0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 1.0],
                    budget::Float64 = 5.0, nbRun::Int = 3,
                    out = joinpath(RESDIR, "EI2_alpha.csv"))
    w = loadSPP(joinpath(DATDIR, "didactic.dat")); graspSPP(w; budget = 0.2)
    _csv(out, "instance;alpha;run;zbest;nbIter;zConstrMoy;zLSMoy")
    for f in instances
        spp = loadSPP(resolvePath(f))
        for a in alphas, r in 1:nbRun
            best, tr = graspSPP(spp; alpha = a, budget = budget, seed = r, tcheck = [budget])
            _app(out, join([f, a, r, best.z, length(tr.zls),
                            round(mean(tr.zconstr), digits = 2),
                            round(mean(tr.zls), digits = 2)], ";"))
        end
        println("  alpha : ", f, " fait")
    end
    println("-> resultats dans ", out)
end

# ---- EI2 : experimentation GRASP de base / ReactiveGRASP
# nbRun runs de budget secondes par instance (graines 1..nbRun)
# on releve le meilleur z toutes les pas secondes
# fichiers : EI2_<variante>_runs.csv, EI2_<variante>_alpha.csv (reactive),
# et la trajectoire du run 1 dans EI2_<variante>_trace_<instance>.csv
function experimentEI2(; variante::Symbol = :base, instances = INSTANCES,
                       alpha::Float64 = 0.3, budget::Float64 = 30.0, nbRun::Int = 10,
                       pas::Float64 = 5.0, alphaSet = collect(0.1:0.1:1.0),
                       Nalpha::Int = 500, delta::Float64 = 5.0,
                       tcheck = nothing, tag::String = "")
    reactive = variante == :reactive
    tcheck = tcheck === nothing ? collect(pas:pas:budget) : collect(Float64, tcheck)
    w = loadSPP(joinpath(DATDIR, "didactic.dat"))
    graspSPP(w; budget = 0.2, reactive = reactive, alphaSet = alphaSet)

    fruns = joinpath(RESDIR, "EI2_$(variante)$(tag)_runs.csv")
    _csv(fruns, "instance;run;nbIter;" * join(["t" * (isinteger(t) ? string(Int(t)) : string(t)) for t in tcheck], ";"))
    falpha = joinpath(RESDIR, "EI2_$(variante)$(tag)_alpha.csv")
    reactive && _csv(falpha, "instance;run;alpha;probaFinale;nbTirages;zMoyLS")

    for f in instances
        spp = loadSPP(resolvePath(f))
        print("  ", rpad(f, 20))
        for r in 1:nbRun
            best, tr = graspSPP(spp; alpha = alpha, budget = budget, seed = r, tcheck = tcheck,
                                reactive = reactive, alphaSet = alphaSet,
                                Nalpha = Nalpha, delta = delta)
            @assert checkSolution(spp, best)
            _app(fruns, join([f, r, length(tr.zls), tr.zcheck...], ";"))
            if reactive
                pf = tr.probas[end]
                for (k, a) in enumerate(alphaSet)
                    idx = findall(==(a), tr.alphas)
                    zm = isempty(idx) ? 0.0 : mean(tr.zls[idx])
                    _app(falpha, join([f, r, a, round(pf[k], digits = 4), length(idx),
                                       round(zm, digits = 2)], ";"))
                end
            end
            if r == 1 && isempty(tag)
                # on sauve la trajectoire du run 1 (max 2000 points)
                ft = joinpath(RESDIR, "EI2_$(variante)_trace_$(replace(f, ".dat" => "")).csv")
                _csv(ft, "iter;zConstr;zLS;zBest;alpha")
                N = length(tr.zls); step = max(1, N ÷ 2000)
                open(ft, "a") do io
                    for i in 1:step:N
                        println(io, join([i, tr.zconstr[i], tr.zls[i], tr.zbest[i], tr.alphas[i]], ";"))
                    end
                end
                if reactive
                    fp = joinpath(RESDIR, "EI2_reactive_probas_$(replace(f, ".dat" => "")).csv")
                    _csv(fp, "maj;" * join(string.(alphaSet), ";"))
                    for (k, p) in enumerate(tr.probas)
                        _app(fp, string(k - 1, ";", join(round.(p, digits = 4), ";")))
                    end
                end
            end
            print(r % 10)
        end
        println()
    end
    println("-> resultats dans ", fruns)
end

# ---- EI2 : etude des parametres de ReactiveGRASP (Nalpha, delta)
# ReactiveGRASP avec differentes valeurs de Nalpha et delta
# on regarde le meilleur z a 0.2 s, 1 s et 5 s -> res/EI2_reactive_params.csv
function etudeReactive(; instances = ["pb_200rnd0400.dat", "pb_500rnd0100.dat",
                                      "pb_500rnd1100.dat", "pb_500rnd1500.dat"],
                       Nalphas = [50, 500, 5000], deltas = [1.0, 5.0],
                       budget::Float64 = 5.0, nbRun::Int = 5,
                       out = joinpath(RESDIR, "EI2_reactive_params.csv"), append::Bool = false)
    w = loadSPP(joinpath(DATDIR, "didactic.dat")); graspSPP(w; budget = 0.2, reactive = true)
    tcheck = [0.2, 1.0, budget]
    append || _csv(out, "instance;Nalpha;delta;run;z0.2;z1;z$(Int(budget));nbIter")
    for f in instances
        spp = loadSPP(resolvePath(f))
        for Na in Nalphas, d in deltas, r in 1:nbRun
            best, tr = graspSPP(spp; budget = budget, seed = r, tcheck = tcheck, reactive = true,
                                Nalpha = Na, delta = d)
            _app(out, join([f, Na, d, r, tr.zcheck..., length(tr.zls)], ";"))
        end
        println("  parametres ReactiveGRASP : ", f, " fait")
    end
    println("-> resultats dans ", out)
end
