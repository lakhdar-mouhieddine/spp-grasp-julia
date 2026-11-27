# lecture d'une instance SPP au format OR-library
#
# format du fichier :
#   ligne 1 : m n  (nb de contraintes, nb de variables)
#   ligne 2 : les couts c_1 ... c_n
#   ensuite pour chaque contrainte : une ligne avec le nb de variables,
#   puis une ligne avec les indices des variables

# on garde la matrice en creux (sinon trop gros pour les grandes instances)
# rows[i] = variables de la contrainte i
# cols[j] = contraintes ou apparait la variable j
struct SPP
    name :: String
    m    :: Int
    n    :: Int
    c    :: Vector{Int}
    rows :: Vector{Vector{Int}}
    cols :: Vector{Vector{Int}}
end

function loadSPP(fname::AbstractString)
    lines = filter(!isempty, strip.(readlines(fname)))
    m, n = parse.(Int, split(lines[1]))
    c = parse.(Int, split(lines[2]))
    @assert length(c) == n "nombre de couts different de n dans $fname"
    rows = [Int[] for _ in 1:m]
    cols = [Int[] for _ in 1:n]
    k = 3
    for i in 1:m
        nb = parse(Int, lines[k])
        if nb > 0
            rows[i] = parse.(Int, split(lines[k+1]))
            k += 2
        else
            k += 1          # contrainte vide -> pas de ligne d'indices
        end
        for j in rows[i]
            push!(cols[j], i)
        end
    end
    return SPP(basename(fname), m, n, c, rows, cols)
end

# matrice A en dense (pour le modele JuMP version prof)
function denseA(spp::SPP)
    A = zeros(Int, spp.m, spp.n)
    for i in 1:spp.m, j in spp.rows[i]
        A[i, j] = 1
    end
    return A
end

# densite de A en %
densite(spp::SPP) = 100 * sum(length, spp.rows) / (spp.m * spp.n)

# on accepte "pb_xxx.dat" ou "dat/pb_xxx.dat"
function resolvePath(fname::AbstractString)
    isfile(fname) && return fname
    p = joinpath(DATDIR, fname)
    isfile(p) && return p
    error("instance introuvable : $fname (ni telle quelle, ni dans $DATDIR)")
end
