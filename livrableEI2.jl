# EI2 - metaheuristiques
# GRASP (version de base) et ReactiveGRASP (version etendue) pour le SPP
#
# a lancer depuis le dossier BouguerraEI :
#   include("livrableEI2.jl")
#   resoudreSPP("pb_500rnd0100.dat")                      # ReactiveGRASP, 60 s
#   resoudreSPP("pb_500rnd0100.dat"; variante=:base)      # GRASP de base
#   experimentationSPP()                                  # les deux, toutes les instances
#   etudeAlphaSPP()                                       # influence de alpha
#   etudeReactiveSPP()                                    # influence de Nalpha et delta

include(joinpath(@__DIR__, "src", "common.jl"))

# GRASP sur une instance pendant budget secondes
# variante=:base -> alpha fixe, variante=:reactive -> ReactiveGRASP
function resoudreSPP(fname::AbstractString; variante::Symbol = :reactive,
                     budget::Float64 = 60.0, alpha::Float64 = 0.3, seed::Int = 1)
    spp = loadSPP(resolvePath(fname))
    println("Instance ", spp.name, " : m = ", spp.m, ", n = ", spp.n,
            " | ", variante == :reactive ? "ReactiveGRASP" : "GRASP (alpha = $alpha)",
            " | budget ", budget, " s")
    best, tr = graspSPP(spp; alpha = alpha, budget = budget, seed = seed,
                        reactive = variante == :reactive)
    @assert checkSolution(spp, best) "solution non admissible !"
    println("  meilleure solution : z = ", best.z, "  (", length(tr.zls), " iterations)")
    for (t, z) in zip(tr.tcheck, tr.zcheck)
        println("    t = ", lpad(round(Int, t), 3), " s : z = ", z)
    end
    spp.n <= 30 && println("  variables a 1 : ", selected(best))
    return best
end

# GRASP de base puis ReactiveGRASP sur toutes les instances, nbRun runs chacune
# attention c'est long : 2 x 11 x nbRun x budget secondes
function experimentationSPP(; budget::Float64 = 60.0, nbRun::Int = 10, alpha::Float64 = 0.3,
                            pas::Float64 = 10.0)
    println("GRASP de base (alpha = $alpha)")
    experimentEI2(; variante = :base, alpha = alpha, budget = budget, nbRun = nbRun, pas = pas)
    println("ReactiveGRASP")
    experimentEI2(; variante = :reactive, budget = budget, nbRun = nbRun, pas = pas)
end

# etude de Nalpha et delta (res/EI2_reactive_params.csv)
etudeReactiveSPP(; budget::Float64 = 5.0, nbRun::Int = 5) = etudeReactive(; budget = budget, nbRun = nbRun)

# etude de alpha pour GRASP de base (res/EI2_alpha.csv)
etudeAlphaSPP(; budget::Float64 = 5.0, nbRun::Int = 3) = etudeAlpha(; budget = budget, nbRun = nbRun)

println("livrableEI2 charge : resoudreSPP(fname) ; experimentationSPP() ; etudeAlphaSPP() ; etudeReactiveSPP()")
