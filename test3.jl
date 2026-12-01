using JuMP, LinearAlgebra, Random, Statistics, Printf

include(joinpath(@__DIR__, "loadSPP.jl"))
include(joinpath(@__DIR__, "setSPP.jl"))
include(joinpath(@__DIR__, "aco.jl"))

const BUDGET = 0.50
const ALPHA_GRASP = 0.80
const P_ROULETTE_ACO = 0.75
const LOT_ACO = 32
const NB_GRAINES = 20
const GRAINE_CAMPAGNE = 2026

const METHODES = (:GRASP, :ACO)
const INSTANCES = [
    "pb_500rnd0100.dat",
    "pb_1000rnd0100.dat",
    "pb_1000rnd0800.dat",
    "pb_2000rnd0100.dat",
    "pb_2000rnd0800.dat",
]

function trouver_instance(nom)
    for chemin in (nom, joinpath(@__DIR__, nom), joinpath(@__DIR__, "Data", nom))
        isfile(chemin) && return abspath(chemin)
    end
    error("Instance introuvable : $nom")
end

function lancer_grasp(C, conflits, rng)
    debut_ns = time_ns()
    budget_ns = round(Int, BUDGET * 1e9)

    # Une première itération complète garantit un score à retourner.
    x = construireSolutionGRASP(C, conflits, ALPHA_GRASP; rng = rng)
    x = rechercheLocaleVND(C, conflits, x)
    meilleur_score = dot(C, x)

    # Redémarrer avec une nouvelle construction tant qu'il reste du temps.
    while time_ns() - debut_ns < budget_ns
        x = construireSolutionGRASP(C, conflits, ALPHA_GRASP; rng = rng)
        x = rechercheLocaleVND(C, conflits, x)
        meilleur_score = max(meilleur_score, dot(C, x))
    end

    return meilleur_score
end

function lancer_aco(C, conflits, rng)
    r = acoSPP(C, conflits;
        fourmis = LOT_ACO,
        p_roulette = P_ROULETTE_ACO,
        budgetSecondes = BUDGET,
        rng = rng,
        retention = 0.90,
        depot = 0.10,
        phi_min = 0.05,
        phi_max = 2.0,
        patience = 8,
        perturber = true,
        ameliorer = rechercheLocaleVND,
    )
    return r.z
end

function mesurer(methode, C, conflits, graine)
    lancer = methode == :GRASP ? lancer_grasp : lancer_aco
    rng = MersenneTwister(graine)

    t0 = time_ns()
    score = lancer(C, conflits, rng)
    temps = (time_ns() - t0) / 1e9

    return (; score, temps)
end

function ecrire_csv(fichier, lignes)
    open(fichier, "w") do io
        println(io, join(keys(first(lignes)), ';'))
        for ligne in lignes
            println(io, join(values(ligne), ';'))
        end
    end
end

function main()
    noms = isempty(ARGS) ? INSTANCES : ARGS
    chemins = unique(trouver_instance.(noms))

    rng_campagne = MersenneTwister(GRAINE_CAMPAGNE)
    graines = randperm(rng_campagne, 1_000_000)[1:NB_GRAINES]

    essais = NamedTuple[]
    resumes = NamedTuple[]
    comparaisons = NamedTuple[]

    @printf("Budget nominal : %.2f s par méthode et par essai\n", BUDGET)
    @printf("GRASP séquentiel + VND : alpha = %.2f\n", ALPHA_GRASP)
    @printf("ACO + VND : p_roulette = %.2f | lot = %d\n",
            P_ROULETTE_ACO, LOT_ACO)
    println("Graines : ", graines)

    for chemin in chemins
        nom = basename(chemin)
        C, A = loadSPP(chemin)
        conflits = trouverConflits(A)

        # Échauffement hors résultats, avec la même configuration.
        for methode in METHODES
            mesurer(methode, C, conflits, 0)
        end

        lignes = NamedTuple[]
        println("\n=== $nom ===")

        for (i, graine) in enumerate(graines)
            # Alterner l'ordre de passage, sans exécution parallèle.
            ordre = isodd(i) ? METHODES : reverse(METHODES)

            for methode in ordre
                r = mesurer(methode, C, conflits, graine)
                push!(lignes, (
                    instance = nom,
                    graine = graine,
                    methode = methode,
                    budget_s = BUDGET,
                    score = r.score,
                    temps_reel_s = r.temps,
                ))
            end
        end

        # Même référence pour les deux méthodes, calculée sur leurs essais.
        reference = maximum(e.score for e in lignes)
        for e in lignes
            ecart = iszero(reference) ? 0.0 :
                    100 * (reference - e.score) / reference
            push!(essais, merge(e, (
                reference_observee = reference,
                ecart_pct = ecart,
            )))
        end

        groupes = Dict(
            methode => filter(e -> e.methode == methode, lignes)
            for methode in METHODES
        )

        for methode in METHODES
            g = groupes[methode]
            scores = [e.score for e in g]
            score_moyen = mean(scores)
            ecart_moyen = iszero(reference) ? 0.0 :
                          100 * (reference - score_moyen) / reference

            r = (
                instance = nom,
                methode = methode,
                reference_observee = reference,
                score_moyen = score_moyen,
                score_min = minimum(scores),
                score_max = maximum(scores),
                ecart_moyen_pct = ecart_moyen,
                temps_moyen_s = mean(e.temps_reel_s for e in g),
                temps_max_s = maximum(e.temps_reel_s for e in g),
                nb_atteintes_reference = count(==(reference), scores),
            )
            push!(resumes, r)

            @printf(
                "%-5s | moyenne %.2f | min %s | max %s | écart %.3f %% | temps moy. %.4f s | temps max %.4f s | réf. %d/%d\n",
                string(methode), r.score_moyen, string(r.score_min),
                string(r.score_max), r.ecart_moyen_pct, r.temps_moyen_s,
                r.temps_max_s, r.nb_atteintes_reference, NB_GRAINES,
            )
        end

        # Comparer les scores deux à deux pour la même graine.
        scores_grasp = Dict(e.graine => e.score for e in groupes[:GRASP])
        scores_aco = Dict(e.graine => e.score for e in groupes[:ACO])
        differences = [scores_aco[g] - scores_grasp[g] for g in graines]

        bilan = (
            instance = nom,
            victoires_aco = count(d -> d > 0, differences),
            egalites = count(iszero, differences),
            victoires_grasp = count(d -> d < 0, differences),
            difference_moyenne_aco_moins_grasp = mean(differences),
        )
        push!(comparaisons, bilan)

        @printf("Face-à-face : ACO %d | égalités %d | GRASP %d\n",
                bilan.victoires_aco, bilan.egalites, bilan.victoires_grasp)
    end

    globales = [
        (
            methode = methode,
            ecart_moyen_pct = mean(
                r.ecart_moyen_pct for r in resumes if r.methode == methode
            ),
            temps_moyen_s = mean(
                r.temps_moyen_s for r in resumes if r.methode == methode
            ),
        )
        for methode in METHODES
    ]
    sort!(globales; by = r -> r.ecart_moyen_pct)

    println("\n=== Bilan global : même poids pour chaque instance ===")
    for r in globales
        @printf("%-5s | écart moyen %.3f %% | temps moyen %.4f s\n",
                string(r.methode), r.ecart_moyen_pct, r.temps_moyen_s)
    end

    @printf("Face-à-face global : ACO %d | égalités %d | GRASP %d\n",
            sum(r.victoires_aco for r in comparaisons),
            sum(r.egalites for r in comparaisons),
            sum(r.victoires_grasp for r in comparaisons))

    suffixe = length(chemins) == 1 ?
        "_" * splitext(basename(only(chemins)))[1] : ""
    dossier = joinpath(@__DIR__, "resultats_test3_0p5s" * suffixe)
    mkpath(dossier)
    ecrire_csv(joinpath(dossier, "essais.csv"), essais)
    ecrire_csv(joinpath(dossier, "resume_instances.csv"), resumes)
    ecrire_csv(joinpath(dossier, "face_a_face.csv"), comparaisons)
    ecrire_csv(joinpath(dossier, "bilan_global.csv"), globales)

    println("\nRésultats : ", dossier)
end

main()