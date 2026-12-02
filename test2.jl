using JuMP, Random, LinearAlgebra, Statistics, Printf

include(joinpath(@__DIR__, "loadSPP.jl"))
include(joinpath(@__DIR__, "setSPP.jl"))
include(joinpath(@__DIR__, "aco.jl"))

const TAILLES_LOT = (1, 2, 4, 8, 16, 32, 64, 128)
const GRAINES = 1:5
const BUDGET = 0.5
const P_ROULETTE = 0.75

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

function lancer_aco(C, conflits, taille, graine)
    return acoSPP(C, conflits;
        fourmis = taille,
        p_roulette = P_ROULETTE,
        budgetSecondes = BUDGET,
        rng = MersenneTwister(graine),
        retention = 0.90,
        depot = 0.10,
        phi_min = 0.05,
        phi_max = 2.0,
        patience = 8,
        perturber = true,
        ameliorer = rechercheLocaleVND,
    )
end

function rangs_decroissants(scores)
    ordre = sortperm(scores; rev=true)
    rangs = zeros(Float64, length(scores))

    i = 1
    while i <= length(ordre)
        j = i
        while j < length(ordre) && scores[ordre[j + 1]] == scores[ordre[i]]
            j += 1
        end

        for k in i:j
            rangs[ordre[k]] = (i + j) / 2
        end

        i = j + 1
    end

    return rangs
end

ecart_pct(z, ref) = ref == 0 ? 0.0 : 100 * (ref - z) / ref

function main(rapport::IO)
    
    function afficher(texte)
        print(stdout, texte)
        print(rapport, texte)
        flush(rapport)
    end
    ligne(args...) = afficher(string(args..., '\n'))
    formater(fmt, args...) = afficher(Printf.format(Printf.Format(fmt), args...))

    noms = isempty(ARGS) ? INSTANCES : ARGS
    chemins = unique(trouver_instance.(noms))

    essais = NamedTuple[]
    resumes = NamedTuple[]

    ligne("Expérience 2 : influence de la taille du lot")
    formater("Budget : %.2f s par configuration\n", BUDGET)
    formater("p_roulette : %.2f\n", P_ROULETTE)
    ligne("Tailles testées : ", join(string.(TAILLES_LOT), ", "))
    ligne("Graines : ", join(string.(collect(GRAINES)), ", "))
    ligne("Références : meilleurs scores observés par instance")
    ligne("Rang max : classement des tailles de lot selon le score maximum obtenu")

    for chemin in chemins
        nom = basename(chemin)
        C, A = loadSPP(chemin)
        conflits = trouverConflits(A)

        ligne("\n=== $nom ===")

        
        lancer_aco(C, conflits, 8, 0)
        essais_instance = NamedTuple[]

        for (i, graine) in enumerate(GRAINES)
            # chaque taille passe une fois à chaque position
            ordre = circshift(collect(TAILLES_LOT), i - 1)

            for taille in ordre
                r = lancer_aco(C, conflits, taille, graine)

                push!(essais_instance, (
                    instance = nom,
                    taille_lot = taille,
                    p_roulette = P_ROULETTE,
                    graine = graine,
                    score_retour = r.z,
                    fourmis = r.nbFourmis,
                    lots_complets = r.nbFourmis ÷ taille,
                    temps_s = r.tempsSecondes,
                ))

            end
        end

        reference = maximum(e.score_retour for e in essais_instance)

        for e in essais_instance
            push!(essais, merge(e, (
                reference_observee = reference,
                ecart_pct = ecart_pct(e.score_retour, reference),
            )))
        end

        groupes = [
            filter(e -> e.taille_lot == taille, essais_instance)
            for taille in TAILLES_LOT
        ]
        maxima = [maximum(e.score_retour for e in g) for g in groupes]
        rangs = rangs_decroissants(maxima)

        ligne("\nInstance : ", nom)
        ligne("Référence observée : ", reference)
        ligne("taille lot | zmin | zmoy  | zmed  | zmax | écart moyen | réf. | rang max | fourmis moy. | lots complets moy.")

        for (i, taille) in enumerate(TAILLES_LOT)
            g = groupes[i]
            scores = [e.score_retour for e in g]
            z_median = median(scores)

            r = (
                instance = nom,
                taille_lot = taille,
                reference_observee = reference,
                score_moyen = mean(scores),
                score_median = z_median,
                score_min = minimum(scores),
                score_max = maxima[i],
                rang_max = rangs[i],
                nb_atteintes_reference = count(==(reference), scores),
                ecart_moyen_pct = ecart_pct(mean(scores), reference),
                fourmis_moyennes = mean(e.fourmis for e in g),
                lots_complets_moyens = mean(e.lots_complets for e in g),
            )
            push!(resumes, r)

            formater(
                "%10d | %4d | %5.2f | %5.2f | %4d | %11.3f %% | %d/%d | %8.1f | %12.1f | %18.1f\n",
                taille, r.score_min, r.score_moyen, r.score_median,
                r.score_max, r.ecart_moyen_pct,
                r.nb_atteintes_reference, length(scores),
                r.rang_max, r.fourmis_moyennes,
                r.lots_complets_moyens
            )
        end
    end

    bilan = [
        (
            taille_lot = taille,
            rang_total = sum(r.rang_max for r in resumes if r.taille_lot == taille),
            ecart_moyen_pct = mean(
                r.ecart_moyen_pct for r in resumes if r.taille_lot == taille
            ),
        )
        for taille in TAILLES_LOT
    ]

    ligne("\nClassement global par écart moyen")
    ligne("Place | taille lot | écart moyen")
    place_ecarts = 1
    for r in sort(bilan; by = r -> r.ecart_moyen_pct)
        formater("%5d | %10d | %11.3f %%\n",
            place_ecarts, r.taille_lot, r.ecart_moyen_pct)
        place_ecarts += 1
    end

    ligne("\nClassement global par somme des rangs sur les scores maxima")
    ligne("Place | taille lot | rang total | écart moyen")
    ordre_rangs = sort(bilan; by = r -> r.rang_total)
    places = rangs_decroissants([-r.rang_total for r in ordre_rangs])
    classement = [
        merge((place = places[i],), r) for (i, r) in enumerate(ordre_rangs)
    ]

    for r in classement
        formater("%5.1f | %10d | %10.1f | %11.3f %%\n",
            r.place, r.taille_lot, r.rang_total, r.ecart_moyen_pct)
    end

    ligne("\nExpérience terminée.")
end

#  remplace le compte rendu du test précédent
open(joinpath(@__DIR__, "expérience_2.txt"), "w") do rapport
    main(rapport)
end
