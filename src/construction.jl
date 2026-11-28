# heuristique de construction (greedy2 de l'article Delorme et al. 2004)
#
# on part de x = 0 et on ajoute des variables tant que c'est admissible
# utilite d'une variable : u_j = c_j / nb de contraintes de j
# (on veut gagner beaucoup en bloquant peu de contraintes)
#
# pour GRASP on tire dans la RCL :
#   limite = umin + alpha*(umax - umin), RCL = les j avec u_j >= limite
#   alpha = 1 -> glouton pur, alpha = 0 -> completement aleatoire
#   (meme convention que l'article)

using Random

utilites(spp::SPP) = [spp.c[j] / max(1, length(spp.cols[j])) for j in 1:spp.n]

# rng = nothing -> glouton deterministe (EI1), en cas d'egalite on prend le plus petit indice
# sinon -> tirage au hasard dans la RCL (pour GRASP)
function construction(spp::SPP; alpha::Float64 = 1.0, rng = nothing,
                      u::Vector{Float64} = utilites(spp))
    s = Solution(spp)
    alive = trues(spp.n)                 # encore possible de l'ajouter ?
    cand = collect(1:spp.n)
    rcl = Int[]
    while !isempty(cand)
        umin, umax = Inf, -Inf
        @inbounds for j in cand
            umin = min(umin, u[j]); umax = max(umax, u[j])
        end
        limite = umin + alpha * (umax - umin) - 1e-12
        empty!(rcl)
        @inbounds for j in cand
            u[j] >= limite && push!(rcl, j)
        end
        jstar = rng === nothing ? rcl[1] : rcl[rand(rng, 1:length(rcl))]
        addVar!(spp, s, jstar)
        # tout ce qui partage une contrainte avec jstar devient impossible
        @inbounds for i in spp.cols[jstar], j in spp.rows[i]
            alive[j] = false
        end
        alive[jstar] = false
        filter!(j -> alive[j], cand)
    end
    return s
end
