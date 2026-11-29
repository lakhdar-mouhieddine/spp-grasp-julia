# GRASP et ReactiveGRASP
#
# GRASP : tant qu'il reste du temps
#   1. construction gloutonne randomisee (avec alpha)
#   2. descente (la meme que l'EI1)
#   3. on garde la meilleure solution
#
# ReactiveGRASP (algo 5 de l'article de Delorme et al.) :
# au lieu de fixer alpha on le tire dans alphaSet avec des probas p_alpha.
# toutes les Nalpha iterations on met a jour les probas :
#   val_alpha = ((moyenne du pool de alpha - zworst) / (zbest - zworst))^delta
#   p_alpha = val_alpha / somme des val
# le pool d'un alpha = les 5 meilleures valeurs trouvees avec ce alpha

using Random, Statistics

# ce qu'on enregistre pendant un run (pour faire les graphiques)
struct GraspTrace
    zconstr :: Vector{Int}      # z apres construction (a chaque iteration)
    zls     :: Vector{Int}      # z apres la descente
    zbest   :: Vector{Int}      # meilleur z jusque la
    alphas  :: Vector{Float64}  # alpha utilise
    tcheck  :: Vector{Float64}  # les temps ou on releve z (en s)
    zcheck  :: Vector{Int}      # meilleur z a ces temps la
    probas  :: Vector{Vector{Float64}}  # historique des probas (reactive)
end

# note le meilleur z pour tous les temps de releve deja depasses
function _releve!(zcheck, tcheck, kcheck::Int, t::Float64, zb::Int)
    while kcheck <= length(tcheck) && tcheck[kcheck] < t
        zcheck[kcheck] = zb
        kcheck += 1
    end
    return kcheck
end

# lance GRASP (ou ReactiveGRASP si reactive=true) pendant budget secondes
# seed = graine pour pouvoir refaire exactement le meme run
function graspSPP(spp::SPP; alpha::Float64 = 0.7, budget::Float64 = 30.0,
                  seed::Int = 1, tcheck = collect(5.0:5.0:budget),
                  reactive::Bool = false,
                  alphaSet::Vector{Float64} = collect(0.1:0.1:1.0),
                  Nalpha::Int = 500, delta::Float64 = 5.0, tailleP::Int = 5,
                  neigh = ALL_NEIGHBORHOODS)
    rng = MersenneTwister(seed)
    u = utilites(spp)
    tcheck = collect(Float64, tcheck)
    tr = GraspTrace(Int[], Int[], Int[], Float64[], tcheck,
                    zeros(Int, length(tcheck)), Vector{Float64}[])

    # variables pour ReactiveGRASP
    nA = length(alphaSet)
    proba = fill(1.0 / nA, nA)
    pools = [Int[] for _ in 1:nA]
    zworst = typemax(Int)
    reactive && push!(tr.probas, copy(proba))

    best = Solution(spp)
    best.z = -1
    kcheck = 1
    t0 = time()
    it = 0
    while time() - t0 < budget
        it += 1
        # 1. choix de alpha
        ia = reactive ? _tirage(rng, proba) : 0
        a = reactive ? alphaSet[ia] : alpha
        # 2. construction + 3. descente
        s = construction(spp; alpha = a, rng = rng, u = u)
        zc = s.z
        descente!(spp, s; neigh = neigh)
        # 4. releves + meilleure solution
        kcheck = _releve!(tr.zcheck, tcheck, kcheck, time() - t0, max(best.z, 0))
        if s.z > best.z
            best = s
        end
        push!(tr.zconstr, zc); push!(tr.zls, s.z)
        push!(tr.zbest, best.z); push!(tr.alphas, a)

        # 5. mise a jour des probas de alpha (ReactiveGRASP)
        if reactive
            zworst = min(zworst, s.z)
            pool = pools[ia]
            push!(pool, s.z); sort!(pool, rev = true)
            length(pool) > tailleP && pop!(pool)
            if it % Nalpha == 0 && best.z > zworst
                val = zeros(nA)
                for k in 1:nA
                    if isempty(pools[k])
                        val[k] = NaN        # alpha jamais tire, on gere en dessous
                    else
                        val[k] = ((mean(pools[k]) - zworst) / (best.z - zworst))^delta
                    end
                end
                # si un alpha a jamais ete tire on lui met la moyenne des autres
                connus = filter(!isnan, val)
                val[isnan.(val)] .= isempty(connus) ? 1.0 : mean(connus)
                # minimum 1e-3 pour qu'un alpha disparaisse pas completement
                val .= max.(val, 1e-3)
                proba .= val ./ sum(val)
                push!(tr.probas, copy(proba))
            end
        end
    end
    _releve!(tr.zcheck, tcheck, kcheck, Inf, best.z)
    return best, tr
end

# tire un indice de alpha selon les probas
function _tirage(rng, proba::Vector{Float64})
    r = rand(rng); acc = 0.0
    for k in eachindex(proba)
        acc += proba[k]
        r <= acc && return k
    end
    return length(proba)
end
