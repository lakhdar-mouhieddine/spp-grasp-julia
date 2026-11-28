# EI1 - metaheuristiques
# glouton + plus profonde descente pour le SPP
#
# a lancer depuis le dossier BouguerraEI :
#   include("livrableEI1.jl")
#   resoudreSPP("pb_100rnd0100.dat")     # une instance (on la cherche aussi dans dat/)
#   experimentationSPP()                 # toutes les instances + solveur MIP

include(joinpath(@__DIR__, "src", "common.jl"))

# glouton puis plus profonde descente (voisinages 0-1, 1-1, 2-1, 1-2)
# exact=true -> on resout aussi a l'optimum avec JuMP pour comparer
function resoudreSPP(fname::AbstractString; exact::Bool = false, timeLimit::Float64 = 600.0)
    spp = loadSPP(resolvePath(fname))
    println("Instance ", spp.name, " : m = ", spp.m, " contraintes, n = ", spp.n, " variables")

    tC = @elapsed s = construction(spp)
    println("  construction gloutonne : z(x0) = ", s.z, "   (", round(tC, digits = 5), " s)")
    spp.n <= 30 && println("    x0 : variables a 1 = ", selected(s))

    tL = @elapsed st = descente!(spp, s)
    println("  plus profonde descente : z(x)  = ", s.z, "   (", round(tL, digits = 5), " s)")
    println("    mouvements appliques : 0-1 = ", st[:n01], ", 1-1 = ", st[:n11],
            ", 2-1 = ", st[:n21], ", 1-2 = ", st[:n12])
    spp.n <= 30 && println("    x : variables a 1 = ", selected(s))
    @assert checkSolution(spp, s) "solution non admissible !"

    if exact && !(HAS_JUMP && (HAS_HIGHS || HAS_GLPK))
        @warn "solveur MIP indisponible : resolution exacte ignoree"
    elseif exact
        r = resoudreExact(spp; timeLimit = timeLimit)
        println("  solveur MIP ($(r.solver))  : z* = ", r.z, "   (", round(r.temps, digits = 2),
                " s, statut ", r.statut, ")")
    end
    return s
end

# lance l'EI1 sur toutes les instances de INSTANCES (src/common.jl)
# resultats dans res/EI1_resultats.csv
experimentationSPP(; exact::Bool = true, timeLimit::Float64 = 600.0) =
    experimentEI1(; exact = exact, timeLimit = timeLimit)

println("livrableEI1 charge : resoudreSPP(fname) ; experimentationSPP()")
