# recherche locale : plus profonde descente avec des echanges k-p
#
# k-p echange = on enleve k variables et on en ajoute p
# voisinages (comme dans l'article de Delorme et al.) :
#   0-1 : ajouter une variable libre          gain = c_j
#   1-1 : enlever k, ajouter j                gain = c_j - c_k
#   2-1 : enlever k1 et k2, ajouter j         gain = c_j - c_k1 - c_k2
#   1-2 : enlever k, ajouter j1 et j2         gain = c_j1 + c_j2 - c_k
#
# astuce pour aller vite : pour une variable j a 0, on regarde ses "bloqueurs"
# = les variables deja dans la solution qui prennent une de ses contraintes.
#   0 bloqueur  -> on peut l'ajouter direct (0-1)
#   1 bloqueur  -> echange 1-1
#   2 bloqueurs -> echange 2-1
#   1-2 : deux variables avec le meme bloqueur k et sans contrainte en commun
# du coup un seul passage sur la matrice suffit pour tout le voisinage.
#
# rq : en unicost (tous les c = 1) le 1-1 et le 2-1 servent a rien,
# il n'y a que le 1-2 (et 0-1) qui peut ameliorer.

const ALL_NEIGHBORHOODS = (:n01, :n11, :n21, :n12)

struct Move
    gain :: Int
    out  :: Tuple{Int,Int}   # variables enlevees (0 = rien)
    inn  :: Tuple{Int,Int}   # variables ajoutees (0 = rien)
    kind :: Symbol
end

function applyMove!(spp::SPP, s::Solution, mv::Move)
    for k in mv.out
        k > 0 && removeVar!(spp, s, k)
    end
    for j in mv.inn
        j > 0 && addVar!(spp, s, j)
    end
    return s
end

# cherche le meilleur mouvement qui ameliore (gain > 0)
# renvoie nothing si on est deja sur un optimum local
# mark = tableau de travail de taille m (pour tester les conflits en 1-2)
function bestMove(spp::SPP, s::Solution, neigh, mark::Vector{Int})
    c = spp.c
    best = Move(0, (0, 0), (0, 0), :none)
    use01 = :n01 in neigh; use11 = :n11 in neigh
    use21 = :n21 in neigh; use12 = :n12 in neigh

    # pour le 1-2 : on garde les paires (bloqueur k, variable j)
    single = Tuple{Int,Int}[]

    @inbounds for j in 1:spp.n
        s.x[j] && continue
        b1 = 0; b2 = 0; nb = 0
        for i in spp.cols[j]
            o = s.owner[i]
            (o == 0 || o == b1 || o == b2) && continue
            nb += 1
            nb == 1 ? (b1 = o) : nb == 2 ? (b2 = o) : break
        end
        if nb == 0
            if use01 && c[j] > best.gain
                best = Move(c[j], (0, 0), (j, 0), :n01)
            end
        elseif nb == 1
            g = c[j] - c[b1]
            if use11 && g > best.gain
                best = Move(g, (b1, 0), (j, 0), :n11)
            end
            use12 && push!(single, (b1, j))
        elseif nb == 2
            g = c[j] - c[b1] - c[b2]
            if use21 && g > best.gain
                best = Move(g, (b1, b2), (j, 0), :n21)
            end
        end
    end

    if use12 && length(single) >= 2
        sort!(single)
        stamp = 0
        a = 1
        @inbounds while a <= length(single)
            k = single[a][1]
            b = a
            while b < length(single) && single[b+1][1] == k
                b += 1
            end
            # on teste toutes les paires (j1, j2) qui ont le meme bloqueur k
            for p in a:b-1
                j1 = single[p][2]
                stamp += 1
                for i in spp.cols[j1]
                    mark[i] = stamp
                end
                for q in p+1:b
                    j2 = single[q][2]
                    g = c[j1] + c[j2] - c[k]
                    g > best.gain || continue
                    if all(i -> mark[i] != stamp, spp.cols[j2])
                        best = Move(g, (k, 0), (j1, j2), :n12)
                    end
                end
            end
            a = b + 1
        end
        fill!(mark, 0)
    end
    return best.gain > 0 ? best : nothing
end

# plus profonde descente : a chaque pas on prend le MEILLEUR mouvement
# jusqu'a ce qu'il n'y en ait plus (optimum local)
# renvoie combien de mouvements de chaque type on a fait
function descente!(spp::SPP, s::Solution; neigh = ALL_NEIGHBORHOODS)
    mark = zeros(Int, spp.m)
    stats = Dict{Symbol,Int}(k => 0 for k in ALL_NEIGHBORHOODS)
    while true
        mv = bestMove(spp, s, neigh, mark)
        mv === nothing && break
        applyMove!(spp, s, mv)
        stats[mv.kind] += 1
    end
    return stats
end
