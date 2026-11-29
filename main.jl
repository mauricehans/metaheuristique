# ===========================================================================
# Utilisation : julia main.jl EI1
#               julia main.jl EI2
#               julia main.jl PARAMETRES
# Pour EI2 et PARAMETRES : julia main.jl EI2 1 10

using Distributed

repertoireCode = @__DIR__
modeDemande = isempty(ARGS) ? "EI2" : uppercase(ARGS[1])

if modeDemande != "EI1" && modeDemande != "EI2" &&
		modeDemande != "COMPARAISON" && modeDemande != "PARAMETRES"
	error("Mode inconnu. Choisir EI1, EI2 ou PARAMETRES.")
end

if modeDemande == "EI1"
	travailleurs = Int[]
elseif modeDemande == "PARAMETRES"
	# Les etudes de travailleurs doivent pouvoir en lancer jusqu'a cinq.
	travailleurs = addprocs(5; exeflags="--project=$(Base.active_project())")
else
	# Pour les autres modes, on garde au plus trois processus de calcul.
	nbTravailleurs = min(3, max(1, Sys.CPU_THREADS - 1))
	travailleurs = addprocs(nbTravailleurs; exeflags="--project=$(Base.active_project())")
end

# Les fonctions appelees par pmap doivent aussi etre chargees sur chaque processus.
@everywhere begin
	using JuMP
	using LinearAlgebra
	using Random

	include(joinpath($repertoireCode, "loadSPP.jl"))
	include(joinpath($repertoireCode, "setSPP.jl"))
	include(joinpath($repertoireCode, "experiences.jl"))
end

function lireBudgetEtRepetitions()
	budgetSecondes = 1.0
	nbRepetitions = 10

	if length(ARGS) >= 2
		budgetSecondes = parse(Float64, ARGS[2])
	end
	if length(ARGS) >= 3
		nbRepetitions = parse(Int, ARGS[3])
	end

	if budgetSecondes <= 0
		error("Le budget doit etre positif.")
	end
	if nbRepetitions <= 0
		error("Le nombre de repetitions doit etre positif.")
	end

	return budgetSecondes, nbRepetitions
end

function main()
	repertoireData = joinpath(@__DIR__, "Data")

	if modeDemande == "EI1"
		cheminRapport = joinpath(@__DIR__, "resultats_EI1.txt")
		lancerEI1(repertoireData, cheminRapport)
	else
		budgetSecondes, nbRepetitions = lireBudgetEtRepetitions()

		if modeDemande == "PARAMETRES"
			cheminRapport = joinpath(@__DIR__, "resultats_parametres.txt")
			lancerEtudeParametres(repertoireData, cheminRapport, travailleurs,
				budgetSecondes, nbRepetitions)
		else
			cheminRapport = joinpath(@__DIR__, "resultats_EI2.txt")
			lancerComparaison(repertoireData, cheminRapport, travailleurs,
				ALPHA_RECOMMANDE, budgetSecondes, nbRepetitions)
		end
	end

	println("Rapport cree : ", cheminRapport)
end

try
	main()
finally
	if !isempty(travailleurs)
		rmprocs(travailleurs)
	end
end
