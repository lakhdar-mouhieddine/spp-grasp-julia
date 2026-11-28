# resolution exacte avec JuMP (HiGHS ou GLPK)

using LinearAlgebra

# on prend HiGHS si il est installe sinon GLPK (au cas ou une machine a pas les deux)
const HAS_HIGHS = try
    @eval using HiGHS
    true
catch
    false
end
const HAS_GLPK = try
    @eval using GLPK
    true
catch
    false
end
(HAS_HIGHS || HAS_GLPK) ||
    @warn "ni HiGHS ni GLPK disponibles : la resolution exacte est desactivee (Pkg.add(\"HiGHS\"))"

# modele JuMP du prof (setSPP.jl de madoc), avec A en dense
function setSPP(C::Vector{Int}, A::Matrix{Int})
    m, n = size(A)
    spp = Model()
    @variable(spp, x[1:n], Bin)
    @objective(spp, Max, dot(C, x))
    @constraint(spp, cte[i = 1:m], sum(A[i, j] * x[j] for j in 1:n) <= 1)
    return spp
end

# meme modele mais en creux : dans chaque contrainte on met juste les variables
# qui y sont. En dense pb_1000rnd0100 ca fait 5 millions de termes donc trop lent
function setSPP(spp::SPP)
    model = Model()
    @variable(model, x[1:spp.n], Bin)
    @objective(model, Max, sum(spp.c[j] * x[j] for j in 1:spp.n))
    @constraint(model, cte[i = 1:spp.m], sum(x[j] for j in spp.rows[i]) <= 1)
    return model
end

# resout l'instance avec une limite de temps
# si la limite est atteinte : z = meilleure solution trouvee, borne = borne sup
function resoudreExact(spp::SPP; solver::Symbol = HAS_HIGHS ? :HiGHS : :GLPK,
                       timeLimit::Float64 = 300.0)
    (HAS_HIGHS || HAS_GLPK) || error("aucun solveur MIP disponible (installer HiGHS ou GLPK)")
    solver == :HiGHS && !HAS_HIGHS && (solver = :GLPK)
    solver == :GLPK && !HAS_GLPK && (solver = :HiGHS)
    model = setSPP(spp)
    if solver == :GLPK
        set_optimizer(model, Base.invokelatest(() -> GLPK.Optimizer))
    else
        set_optimizer(model, Base.invokelatest(() -> HiGHS.Optimizer))
        set_attribute(model, "threads", 1)
    end
    set_silent(model)
    set_time_limit_sec(model, timeLimit)
    t = @elapsed optimize!(model)
    st = termination_status(model)
    z = has_values(model) ? round(Int, objective_value(model)) : -1
    ob = objective_bound(model)
    borne = isfinite(ob) ? round(Int, floor(ob + 1e-6)) : -1   # -1 si pas de borne
    x = has_values(model) ? round.(Int, value.(model[:x])) : Int[]
    return (z = z, borne = borne, statut = st, temps = t, x = x, solver = solver)
end
