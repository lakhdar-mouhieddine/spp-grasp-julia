# une solution du SPP
#
# idee : chaque contrainte est <= 1 donc elle est soit libre soit prise par
# UNE seule variable. On stocke owner[i] = la variable qui prend la
# contrainte i (0 si libre). Comme ca tester si on peut ajouter une
# variable c'est juste regarder ses contraintes.

mutable struct Solution
    x     :: Vector{Bool}   # x[j] = 1 si j est dans la solution
    owner :: Vector{Int}    # owner[i] = variable qui occupe la contrainte i (0 sinon)
    z     :: Int            # valeur de la solution
end

Solution(spp::SPP) = Solution(falses(spp.n), zeros(Int, spp.m), 0)

Base.copy(s::Solution) = Solution(copy(s.x), copy(s.owner), s.z)

# est ce qu'on peut mettre j a 1 sans conflit
isFree(spp::SPP, s::Solution, j::Int) = all(i -> s.owner[i] == 0, spp.cols[j])

function addVar!(spp::SPP, s::Solution, j::Int)
    @inbounds for i in spp.cols[j]
        s.owner[i] = j
    end
    s.x[j] = true
    s.z += spp.c[j]
    return s
end

function removeVar!(spp::SPP, s::Solution, j::Int)
    @inbounds for i in spp.cols[j]
        s.owner[i] = 0
    end
    s.x[j] = false
    s.z -= spp.c[j]
    return s
end

# verif de la solution en repartant de zero (pour etre sur qu'on a pas de bug)
function checkSolution(spp::SPP, s::Solution)
    for i in 1:spp.m
        count(j -> s.x[j], spp.rows[i]) <= 1 || return false
    end
    return s.z == sum(spp.c[j] for j in 1:spp.n if s.x[j]; init = 0)
end

selected(s::Solution) = findall(s.x)
