using JuMP, LinearAlgebra, Random
include("loadSPP.jl")
include("setSPP.jl")
include("aco.jl")

f = isempty(ARGS) ? joinpath(@__DIR__, "Data", "didactic.dat") : ARGS[1]
seed = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : rand(RandomDevice(), 1:1_000_000_000)
C, A = loadSPP(f)

# Échauffement sur la petite instance, hors chronomètre
C_test, A_test = loadSPP(joinpath(@__DIR__, "Data", "didactic.dat"))
conflits_test = trouverConflits(A_test)
acoSPP(C_test, conflits_test;
       iterations=2, fourmis=2, rng=MersenneTwister(seed))

# 1. Prétraitement : calcul des conflits
t0 = time_ns()
conflits = trouverConflits(A)
t_conflits = (time_ns() - t0) / 1e9

# 2. Glouton seul, comme référence
t0 = time_ns()
x0 = construireSolutionInitiale(C, conflits)
t_glouton = (time_ns() - t0) / 1e9

# 3. Solveur complet : VND + recherche locale + ACO
rng = MersenneTwister(seed)
t0 = time_ns()
r = acoSPP(C, conflits; rng=rng)
t_aco = (time_ns() - t0) / 1e9

# Vérifications hors chronomètre
x = construireFourmi(C, conflits, ones(length(C)), 0.0, MersenneTwister(seed))
@assert x == x0
@assert all(A * x .<= 1)
@assert all(A * r.x .<= 1)
@assert dot(C, r.x) == r.z
@assert issorted(r.historique)

println("Instance : ", f, " | graine : ", seed)
println("Glouton seul : z = ", dot(C, x0), " | ", t_glouton, " s")
println("VND + ACO : z = ", r.z, " | ", t_aco, " s")
println("Prétraitement des conflits : ", t_conflits, " s")
println("Total conflits + solveur ACO : ", t_conflits + t_aco, " s")