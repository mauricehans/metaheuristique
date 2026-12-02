using JuMP, Random, LinearAlgebra, Statistics, Printf

include(joinpath(@__DIR__, "loadSPP.jl"))
include(joinpath(@__DIR__, "setSPP.jl"))
include(joinpath(@__DIR__, "aco.jl"))

const PROBABILITES = (0.0, 0.25, 0.50, 0.75, 1.0)
const GRAINES = 1:5
const BUDGET = 0.5
const TAILLE_DEFAUT = 8

const INSTANCES_DEFAUT = [
    "pb_500rnd0100.dat",
    "pb_1000rnd0100.dat",
    "pb_1000rnd0800.dat",
    "pb_2000rnd0100.dat",
    "pb_2000rnd0800.dat",
]

function trouver_instance(nom)
    candidats = (
        nom,
        joinpath(@__DIR__, nom),
        joinpath(@__DIR__, "Data", nom),
    )

    for chemin in candidats
        isfile(chemin) && return abspath(chemin)
    end

    error("Instance introuvable : $nom. Indique son chemin ou place-la dans Data/.")
end

function lancer_aco(C, conflits, p, taille, graine, budget)
    return acoSPP(C, conflits;
        fourmis = taille,
        p_roulette = p,
        rng = MersenneTwister(graine),
        budgetSecondes = budget,
        retention = 0.90,
        depot = 0.10,
        phi_min = 0.05,
        phi_max = 2.0,
        patience = 8,
        perturber = true,
        ameliorer = rechercheLocaleVND,
    )
end

function ecrire_csv(fichier, entete, lignes)
    open(fichier, "w") do io
        println(io, join(entete, ';'))
        for ligne in lignes
            println(io, join(ligne, ';'))
        end
    end
end

function ecart_relatif(score, reference)
    return reference == 0 ? 0.0 : 100 * (reference - score) / reference
end

# meilleur score reçoit la premiere place en  egalalite

function rangs_decroissants(scores)
    ordre = sortperm(scores; rev=true)
    rangs = zeros(Float64, length(scores))

    i = 1
    while i <= length(ordre)
        j = i

        while j < length(ordre) && scores[ordre[j + 1]] == scores[ordre[i]]
            j += 1
        end

        rang_moyen = (i + j) / 2
        for k in i:j
            rangs[ordre[k]] = rang_moyen
        end

        i = j + 1
    end

    return rangs
end

function main(rapport::IO)
    # un seul message formaté
    function afficher(texte)
        print(stdout, texte)
        print(rapport, texte)
        flush(rapport)
    end
    ligne(args...) = afficher(string(args..., '\n'))
    formater(fmt, args...) = afficher(Printf.format(Printf.Format(fmt), args...))

    taille = isempty(ARGS) ? TAILLE_DEFAUT : parse(Int, ARGS[1])
    taille > 0 || error("Le nombre de fourmis par lot doit être positif.")

    noms = length(ARGS) >= 2 ? ARGS[2:end] : INSTANCES_DEFAUT
    chemins = unique(trouver_instance.(noms))

    essais = NamedTuple[]
    resumes = NamedTuple[]

    formater("Lot : %d | Budget : %.1f s | Graines : %s\n",
        taille, BUDGET, string(GRAINES))
    ligne("Probabilités testées : ", PROBABILITES)

    for chemin in chemins
        nom = basename(chemin)
        C, A = loadSPP(chemin)
        conflits = trouverConflits(A)

        ligne("\n=== $nom ===")

        # echauffement 
        lancer_aco(C, conflits, 0.50, taille, 0, BUDGET)

        essais_instance = NamedTuple[]

        for (i, graine) in enumerate(GRAINES)
            # 5 graines chaque p passe une fois à chaque position
            ordre = circshift(collect(PROBABILITES), i - 1)

            for p in ordre
                r = lancer_aco(C, conflits, p, taille, graine, BUDGET)

                push!(essais_instance, (
                    instance = nom,
                    taille = taille,
                    p = p,
                    graine = graine,
                    z = r.z,
                    fourmis = r.nbFourmis,
                    temps = r.tempsSecondes,
                ))

                formater(
                    "p = %.2f | graine %d | score retour %s | fourmis %d | %.3f s\n",
                    p, graine, string(r.z), r.nbFourmis, r.tempsSecondes
                )
            end
        end

        # Meilleur score observerpour cette instance, pas un optimum certifié.
        z_ref = maximum(e.z for e in essais_instance)

        for e in essais_instance
            push!(essais, merge(e, (
                reference = z_ref,
                ecart_pct = ecart_relatif(e.z, z_ref),
            )))
        end

        groupes = [
            filter(e -> e.p == p, essais_instance)
            for p in PROBABILITES
        ]

        maxima = [maximum(e.z for e in groupe) for groupe in groupes]
        rangs = rangs_decroissants(maxima)

        ligne("\nRésumé de $nom (référence observée : $z_ref)")

        for (i, p) in enumerate(PROBABILITES)
            groupe = groupes[i]
            scores = [e.z for e in groupe]
            z_moyen = mean(scores)
            ecart_moyen = ecart_relatif(z_moyen, z_ref)
            nb_atteintes = count(==(z_ref), scores)
            fourmis_moyennes = mean(e.fourmis for e in groupe)

            push!(resumes, (
                instance = nom,
                taille = taille,
                p = p,
                reference = z_ref,
                score_moyen = z_moyen,
                score_min = minimum(scores),
                score_max = maxima[i],
                rang_max = rangs[i],
                nb_atteintes_reference = nb_atteintes,
                ecart_type = std(scores),
                ecart_moyen_pct = ecart_moyen,
                fourmis_moyennes = fourmis_moyennes,
            ))

            formater(
                "p = %.2f | moyenne %.2f | min %s | max %s | rang max %.1f | référence %d/%d | écart %.3f %% | fourmis moy. %.1f\n",
                p, z_moyen, string(minimum(scores)), string(maxima[i]),
                rangs[i], nb_atteintes, length(scores), ecart_moyen,
                fourmis_moyennes
            )
        end
    end

    #chaque instance compte autant dans les deux classements
    bilan = [
        (
            p = p,
            rang_total = sum(r.rang_max for r in resumes if r.p == p),
            ecart_moyen_pct = mean(r.ecart_moyen_pct for r in resumes if r.p == p),
        )
        for p in PROBABILITES
    ]

    classement_ecarts = sort(bilan; by = r -> r.ecart_moyen_pct)

    ligne("\n=== Classement par écart moyen : plus petit = meilleur ===")
    for r in classement_ecarts
        formater("p = %.2f | écart moyen : %.3f %%\n",
            r.p, r.ecart_moyen_pct)
    end

    classement_rangs = sort(bilan; by = r -> r.rang_total)

    # inversion du signe  un total plus petit reçoit une meilleure place
    places = rangs_decroissants([-r.rang_total for r in classement_rangs])

    ligne("\n=== Classement par somme des rangs sur les scores maximaux ===")
    for (i, r) in enumerate(classement_rangs)
        formater(
            "Place %.1f | p = %.2f | rang total %.1f | écart moyen %.3f %%\n",
            places[i], r.p, r.rang_total, r.ecart_moyen_pct
        )
    end

    budget_nom = replace(string(BUDGET), "." => "p")
    dossier = joinpath(@__DIR__, "resultats_p_roulette_lot$(taille)_$(budget_nom)s")
    mkpath(dossier)

    ecrire_csv(
        joinpath(dossier, "essais.csv"),
        ("instance", "taille_lot", "p_roulette", "graine", "score_retour",
         "fourmis", "temps_s", "reference_observee", "ecart_pct"),
        ((e.instance, e.taille, e.p, e.graine, e.z, e.fourmis, e.temps,
          e.reference, e.ecart_pct) for e in essais),
    )

    ecrire_csv(
        joinpath(dossier, "resume.csv"),
        ("instance", "taille_lot", "p_roulette", "reference_observee",
         "score_moyen", "score_min", "score_max", "rang_max",
         "nb_atteintes_reference", "ecart_type_score", "ecart_moyen_pct",
         "fourmis_moyennes"),
        ((r.instance, r.taille, r.p, r.reference, r.score_moyen, r.score_min,
          r.score_max, r.rang_max, r.nb_atteintes_reference, r.ecart_type,
          r.ecart_moyen_pct, r.fourmis_moyennes) for r in resumes),
    )

    ecrire_csv(
        joinpath(dossier, "classement_rangs.csv"),
        ("place", "p_roulette", "rang_total", "ecart_moyen_pct"),
        ((places[i], r.p, r.rang_total, r.ecart_moyen_pct)
         for (i, r) in enumerate(classement_rangs)),
    )

    ligne("\nRésultats : ", dossier)
end

#  remplace le compte rendu du test précédent
open(joinpath(@__DIR__, "expérience_1.txt"), "w") do rapport
    main(rapport)
end
