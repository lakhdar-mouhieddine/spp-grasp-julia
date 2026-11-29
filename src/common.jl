# charge tous les fichiers du projet

const ROOTDIR = normpath(joinpath(@__DIR__, ".."))
const DATDIR  = joinpath(ROOTDIR, "dat")
const RESDIR  = joinpath(ROOTDIR, "res")

# les instances qu'on utilise pour les experimentations
# 10 instances choisies (tailles, densites et couts differents)
# + pb_2000rnd0100 ajoutee apres coup car les autres etaient trop faciles pour GRASP
const INSTANCES = [
    "pb_100rnd0100.dat", "pb_100rnd0400.dat",
    "pb_200rnd0100.dat", "pb_200rnd0400.dat",
    "pb_500rnd0100.dat", "pb_500rnd0600.dat",
    "pb_500rnd1100.dat", "pb_500rnd1500.dat",
    "pb_500rnd1800.dat", "pb_1000rnd0100.dat",
    "pb_2000rnd0100.dat",
]

include("instance.jl")
include("solution.jl")
include("construction.jl")
include("localsearch.jl")
# JuMP sert seulement pour la resolution exacte
# si il est pas installe on continue sans (le reste marche quand meme)
const HAS_JUMP = try
    @eval using JuMP
    true
catch
    @warn "JuMP indisponible : la resolution exacte est desactivee (Pkg.add(\"JuMP\"))"
    false
end
HAS_JUMP && include("exact.jl")
include("grasp.jl")
include("experiments.jl")
