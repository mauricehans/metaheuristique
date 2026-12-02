using JuMP, LinearAlgebra, Random, Statistics, Printf

include(joinpath(@__DIR__, "loadSPP.jl"))
include(joinpath(@__DIR__, "setSPP.jl"))
include(joinpath(@__DIR__, "aco.jl"))

const BUDGET = 0.50
const BUDGET_NS = round(Int, BUDGET * 1e9)
const NB_ESSAIS = 20

const ALPHA_GRASP = 0.80
const P_ROULETTE_ACO = 0.75
const LOT_ACO = 32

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

function lancer_grasp(C, conflits)
    debut = time_ns()

    # Appel à la fonction d'origine : pas de graine imposée au GRASP.
    x = construireSolutionGRASP(C, conflits, ALPHA_GRASP)
    x = rechercheLocaleVND(C, conflits, x)
    meilleur_score = dot(C, x)

    while time_ns() - debut < BUDGET_NS
        x = construireSolutionGRASP(C, conflits, ALPHA_GRASP)
        x = rechercheLocaleVND(C, conflits, x)
        meilleur_score = max(meilleur_score, dot(C, x))
    end

    return (; score = meilleur_score, temps_s = (time_ns() - debut) / 1e9)
end

function lancer_aco(C, conflits, graine)
    #initialisation du geneerateur est hors chronomètre
    rng = MersenneTwister(graine)

    debut = time_ns()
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

    return (; score = r.z, temps_s = (time_ns() - debut) / 1e9)
end

function tirer_graine_aco(rng, graines_utilisees)
    while true
        graine = rand(rng, 1:1_000_000_000)
        if !(graine in graines_utilisees)
            push!(graines_utilisees, graine)
            return graine
        end
    end
end

function ecart_pct(score, reference)
    return iszero(reference) ? 0.0 : 100 * (reference - score) / reference
end

function main(rapport::IO)
    # un seul message formater
    function afficher(texte)
        print(stdout, texte)
        print(rapport, texte)
        flush(rapport)
    end
    ligne(args...) = afficher(string(args..., '\n'))
    formater(fmt, args...) = afficher(Printf.format(Printf.Format(fmt), args...))

    noms = isempty(ARGS) ? INSTANCES : ARGS
    chemins = unique(trouver_instance.(noms))

    # le générateur sert uniquement à tirer les graines des essais ACO
    rng_graines_aco = RandomDevice()
    graines_utilisees = Set{Int}()

    essais = NamedTuple[]
    resumes = NamedTuple[]

    ligne("Expérience 3 : comparaison GRASP et ACO à budget égal")
    formater("Budget : %.2f s par méthode et par essai\n", BUDGET)
    formater("GRASP : alpha = %.2f + VND\n", ALPHA_GRASP)
    formater("ACO : p_roulette = %.2f | lot = %d + VND\n",
            P_ROULETTE_ACO, LOT_ACO)
    ligne("Répétitions par méthode et par instance : ", NB_ESSAIS)
    ligne("Référence : meilleur score observé entre les deux méthodes")

    for chemin in chemins
        nom = basename(chemin)
        C, A = loadSPP(chemin)
        conflits = trouverConflits(A)

        ligne("\nInstance : ", nom)

        # echaufement  graine 0 n'est jamais mesurée
        lancer_grasp(C, conflits)
        lancer_aco(C, conflits, 0)

        lignes = NamedTuple[]

        for repetition in 1:NB_ESSAIS
            
            ordre = isodd(repetition) ? METHODES : reverse(METHODES)

            for methode in ordre
                if methode == :ACO
                    graine = tirer_graine_aco(rng_graines_aco, graines_utilisees)
                    mesure = lancer_aco(C, conflits, graine)
                else
                    graine = missing
                    mesure = lancer_grasp(C, conflits)
                end

                push!(lignes, (
                    instance = nom,
                    repetition = repetition,
                    methode = methode,
                    graine_aco = graine,
                    budget_s = BUDGET,
                    score = mesure.score,
                    temps_reel_s = mesure.temps_s,
                ))

            end
        end

        reference = maximum(e.score for e in lignes)

        for e in lignes
            push!(essais, merge(e, (
                reference_observee = reference,
                ecart_pct = ecart_pct(e.score, reference),
            )))
        end

        ligne("Référence : ", reference)
        ligne("méthode | zmin | zmoy  | zmed  | zmax | écart moyen | réf.")

        for methode in METHODES
            groupe = filter(e -> e.methode == methode, lignes)
            scores = [e.score for e in groupe]
            temps = [e.temps_reel_s for e in groupe]

            resume = (
                instance = nom,
                methode = methode,
                nb_essais = length(scores),
                reference_observee = reference,
                score_moyen = mean(scores),
                score_median = median(scores),
                score_min = minimum(scores),
                score_max = maximum(scores),
                ecart_type_score = std(scores),
                nb_atteintes_reference = count(==(reference), scores),
                ecart_moyen_pct = ecart_pct(mean(scores), reference),
                temps_moyen_s = mean(temps),
                temps_max_s = maximum(temps),
            )
            push!(resumes, resume)

            formater(
                "%-7s | %4d | %5.2f | %5.2f | %4d | %11.3f %% | %d/%d\n",
                string(methode), resume.score_min, resume.score_moyen,
                resume.score_median, resume.score_max,
                resume.ecart_moyen_pct, resume.nb_atteintes_reference,
                resume.nb_essais
            )
        end
    end

    bilan = [
        (
            methode = methode,
            nb_instances = length(chemins),
            ecart_moyen_pct = mean(
                r.ecart_moyen_pct for r in resumes if r.methode == methode
            ),
            temps_moyen_s = mean(
                r.temps_moyen_s for r in resumes if r.methode == methode
            ),
            nb_instances_avec_reference = count(
                r -> r.methode == methode && r.nb_atteintes_reference > 0,
                resumes,
            ),
        )
        for methode in METHODES
    ]
    sort!(bilan; by = r -> r.ecart_moyen_pct)

    ligne("\nBilan global — même poids pour chaque instance")
    ligne("méthode | écart moyen | référence atteinte")
    for r in bilan
        formater(
            "%-7s | %11.3f %% | %d/%d instances\n",
            string(r.methode), r.ecart_moyen_pct,
            r.nb_instances_avec_reference, r.nb_instances,
        )
    end

end


open(joinpath(@__DIR__, "expérience_3.txt"), "w") do rapport
    main(rapport)
end
