const INSTANCES_EXPERIENCE = [
	"pb_500rnd0100.dat",#323
	"pb_1000rnd0100.dat",#67*
	"pb_1000rnd0800.dat",#175
	"pb_2000rnd0100.dat",#40*
	"pb_2000rnd0800.dat"#135
]

# Tailles variees, avec le meme niveau de densite (0100).
const INSTANCES_ALPHA = [
	"pb_100rnd0100.dat",
	"pb_200rnd0100.dat",
	"pb_500rnd0100.dat",
	"pb_1000rnd0100.dat",
	"pb_2000rnd0100.dat"
]
const INSTANCE_TRAVAILLEURS = "pb_2000rnd0100.dat"
const ALPHAS_EXPERIENCE = [step / 10 for step in 0:10]
const ALPHA_RECOMMANDE = 0.8

function executerEI1(C, conflits, budgetSecondes, graine)
	Random.seed!(graine)
	debut = time_ns()
	budgetNanosecondes = UInt64(budgetSecondes * 1e9)
	meilleureValeur = typemin(Int)
	valeurInitialeAssociee = typemin(Int)
	nbIterations = 0

	while time_ns() - debut < budgetNanosecondes
		xInitiale = construireSolutionInitiale(C, conflits)
		xFinale = rechercheLocale11(C, conflits, xInitiale)
		valeurFinale = dot(C, xFinale)

		if valeurFinale > meilleureValeur
			meilleureValeur = valeurFinale
			valeurInitialeAssociee = dot(C, xInitiale)
		end
		nbIterations += 1
	end

	return (
		initiale=valeurInitialeAssociee,
		finale=meilleureValeur,
		iterations=nbIterations
	)
end

function executerEI2(C, conflits, alpha, budgetSecondes, graine)
	Random.seed!(graine)
	debut = time_ns()
	budgetNanosecondes = UInt64(budgetSecondes * 1e9)
	meilleureValeur = typemin(Int)
	valeurInitialeAssociee = typemin(Int)
	nbIterations = 0

	while time_ns() - debut < budgetNanosecondes
		xInitiale = construireSolutionGRASP(C, conflits, alpha)
		xFinale = rechercheLocaleVND(C, conflits, xInitiale)
		valeurFinale = dot(C, xFinale)

		if valeurFinale > meilleureValeur
			meilleureValeur = valeurFinale
			valeurInitialeAssociee = dot(C, xInitiale)
		end
		nbIterations += 1
	end

	return (
		initiale=valeurInitialeAssociee,
		finale=meilleureValeur,
		iterations=nbIterations
	)
end

function ecrireBilanEI2Comparaison(rapport, titre, resultats)
	initiales = [resultat.initiale for resultat in resultats]
	finales = [resultat.finale for resultat in resultats]

	println(rapport, "\n", titre)
	println(rapport, "Valeur initiale moyenne avant VND : ", sum(initiales) / length(initiales))
	println(rapport, "Valeur finale zmin / zmoy / zmax : ",
		minimum(finales), " / ", sum(finales) / length(finales), " / ", maximum(finales))
	println(rapport, "Iterations totales : ",
		sum(resultat.iterations for resultat in resultats))
end

function ecrireBilanEI1Comparaison(rapport, titre, resultats)
	initiales = [resultat.initiale for resultat in resultats]
	finales = [resultat.finale for resultat in resultats]

	println(rapport, "\n", titre)
	println(rapport, "Valeur initiale EI1 : ", sum(initiales) / length(initiales))
	println(rapport, "Valeur apres recherche locale 1-1 : ", sum(finales) / length(finales))
	println(rapport, "Iterations totales : ",
		sum(resultat.iterations for resultat in resultats))
end

function lancerEI1(repertoireData, cheminRapport)
	fichiers = String[]
	for nom in readdir(repertoireData)
		chemin = joinpath(repertoireData, nom)
		if isfile(chemin) && endswith(nom, ".dat") && !startswith(nom, ".")
			push!(fichiers, nom)
		end
	end
	sort!(fichiers)
	isempty(fichiers) && error("Aucune instance trouvee dans $repertoireData")

	# Une premiere execution compile les fonctions avant les mesures.
	Cchauffe, Achauffe = loadSPP(joinpath(repertoireData, fichiers[1]))
	conflitsChauffe = trouverConflits(Achauffe)
	xChauffe = construireSolutionInitiale(Cchauffe, conflitsChauffe)
	rechercheLocale11(Cchauffe, conflitsChauffe, xChauffe)
	GC.gc()

	open(cheminRapport, "w") do rapport
		println(rapport, "Benchmark EI1 : construction gloutonne + recherche locale 1-1")
		println(rapport, "Temps en secondes ; chargement exclu ; apres chauffe JIT.")
		println(rapport, "Nombre d'instances : ", length(fichiers))

		for nom in fichiers
			C, A = loadSPP(joinpath(repertoireData, nom))

			debut = time_ns()
			conflits = trouverConflits(A)
			xInitiale = construireSolutionInitiale(C, conflits)
			tempsConstruction = (time_ns() - debut) / 1e9

			debut = time_ns()
			xFinale = rechercheLocale11(C, conflits, xInitiale)
			tempsAmelioration = (time_ns() - debut) / 1e9

			valeurInitiale = dot(C, xInitiale)
			valeurFinale = dot(C, xFinale)

			println(rapport, "\n============================================================")
			println(rapport, "Instance : ", nom)
			println(rapport, "Temps de construction (conflits + glouton) (s) : ", tempsConstruction)
			println(rapport, "Temps d'amelioration 1-1 (s) : ", tempsAmelioration)
			println(rapport, "Temps total (s) : ", tempsConstruction + tempsAmelioration)
			println(rapport, "Valeur initiale : ", valeurInitiale)
			println(rapport, "Valeur apres amelioration : ", valeurFinale)
		end
	end
end

function lancerComparaison(repertoireData, cheminRapport, travailleurs, alpha, budgetSecondes, nbRepetitions)
	open(cheminRapport, "w") do rapport
		println(rapport, "Comparaison EI1 / EI2 a budget egal")
		println(rapport, "EI1 : glouton + recherche locale 1-1")
		println(rapport, "EI2 : GRASP (alpha = ", alpha, ") + VND")
		println(rapport, "Budget par repetition (s) : ", budgetSecondes)

		for (numeroInstance, nom) in enumerate(INSTANCES_EXPERIENCE)
			C, A = loadSPP(joinpath(repertoireData, nom))
			conflits = trouverConflits(A)
			pool = WorkerPool(travailleurs)

			resultatsEI1 = pmap(pool, 1:nbRepetitions) do repetition
				graine = 100000 * numeroInstance + repetition
				executerEI1(C, conflits, budgetSecondes, graine)
			end
			resultatsEI2 = pmap(pool, 1:nbRepetitions) do repetition
				graine = 100000 * numeroInstance + repetition
				executerEI2(C, conflits, alpha, budgetSecondes, graine)
			end

			ecrireBilanEI1Comparaison(rapport, "Instance : $nom ; EI1", resultatsEI1)
			ecrireBilanEI2Comparaison(rapport, "Instance : $nom ; EI2", resultatsEI2)
			flush(rapport)
		end
	end
end

function lancerEtudeParametres(repertoireData, cheminRapport, travailleurs, budgetSecondes, nbRepetitions)
	open(cheminRapport, "w") do rapport
		println(rapport, "Etude des parametres GRASP + VND")
		println(rapport, "Budget par repetition (s) : ", budgetSecondes)
		println(rapport, "Repetitions par configuration : ", nbRepetitions)

		scoresAlpha = zeros(Float64, length(ALPHAS_EXPERIENCE))
		nombreTravailleursAlpha = min(3, length(travailleurs))
		poolAlpha = WorkerPool(travailleurs[1:nombreTravailleursAlpha])

		println(rapport, "\n1. Influence de alpha avec ", nombreTravailleursAlpha,
			" travailleurs sur : ", INSTANCES_ALPHA)
		for (numeroInstance, nom) in enumerate(INSTANCES_ALPHA)
			C, A = loadSPP(joinpath(repertoireData, nom))
			conflits = trouverConflits(A)
			moyennes = Float64[]

			for alpha in ALPHAS_EXPERIENCE
				resultats = pmap(poolAlpha, 1:nbRepetitions) do repetition
					graine = 100000 * numeroInstance + repetition
					executerEI2(C, conflits, alpha, budgetSecondes, graine)
				end

				valeurs = [resultat.finale for resultat in resultats]
				moyenne = sum(valeurs) / nbRepetitions
				push!(moyennes, moyenne)
				println(rapport, "\nInstance : ", nom, " ; alpha : ", alpha)
				println(rapport, "zmin / zmoy / zmax : ",
					minimum(valeurs), " / ", moyenne, " / ", maximum(valeurs))
				flush(rapport)
			end

			meilleureMoyenne = maximum(moyennes)
			for i in eachindex(ALPHAS_EXPERIENCE)
				scoresAlpha[i] += moyennes[i] / meilleureMoyenne
			end
		end

		for i in eachindex(ALPHAS_EXPERIENCE)
			scoresAlpha[i] /= length(INSTANCES_ALPHA)
			println(rapport, "\nScore normalise alpha = ", ALPHAS_EXPERIENCE[i],
				" : ", scoresAlpha[i])
		end
		alphaChoisi = ALPHAS_EXPERIENCE[argmax(scoresAlpha)]
		println(rapport, "\nAlpha choisi : ", alphaChoisi)

		println(rapport, "\n2. Influence du nombre de travailleurs sur ",
			INSTANCE_TRAVAILLEURS, " avec alpha = ", alphaChoisi)
		C, A = loadSPP(joinpath(repertoireData, INSTANCE_TRAVAILLEURS))
		conflits = trouverConflits(A)

		for nombreTravailleurs in (1, 2, 3, 5)
			pool = WorkerPool(travailleurs[1:nombreTravailleurs])
			debut = time_ns()
			resultats = pmap(pool, 1:nbRepetitions) do repetition
				graine = 500000 + repetition
				executerEI2(C, conflits, alphaChoisi, budgetSecondes, graine)
			end
			tempsTotal = (time_ns() - debut) / 1e9
			valeurs = [resultat.finale for resultat in resultats]

			println(rapport, "\nTravailleurs : ", nombreTravailleurs)
			println(rapport, "zmin / zmoy / zmax : ",
				minimum(valeurs), " / ", sum(valeurs) / nbRepetitions, " / ", maximum(valeurs))
			println(rapport, "Temps total distribue (s) : ", tempsTotal)
			flush(rapport)
		end
	end
end
