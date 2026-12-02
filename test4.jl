# Usage : julia test4.jl [instance1.dat instance2.dat ...]
using JuMP, LinearAlgebra, Random, Statistics, Printf
include(joinpath(@__DIR__, "loadSPP.jl"))
include(joinpath(@__DIR__, "setSPP.jl"))
include(joinpath(@__DIR__, "aco.jl"))

const FENETRE_NS = UInt64(1_000_000_000)
const LOT_ACO4 = 32
const LOTS_PAR_EXECUTION4 = 2
const CONSTRUCTIONS_GRASP4 = LOT_ACO4 * LOTS_PAR_EXECUTION4
const REPETITIONS_TEST4 = 20
const INSTANCES_TEST4 = [
    "pb_500rnd0100.dat", "pb_1000rnd0100.dat", "pb_1000rnd0800.dat",
    "pb_2000rnd0100.dat", "pb_2000rnd0800.dat",
]

function chemin_test4(nom)
    for chemin in (nom, joinpath(@__DIR__, nom), joinpath(@__DIR__, "Data", nom))
        isfile(chemin) && return abspath(chemin)
    end
    error("Instance introuvable : $nom")
end

function execution_grasp4(C, conflits)
    meilleur = typemin(eltype(C))
    for _ in 1:CONSTRUCTIONS_GRASP4
        x = construireSolutionGRASP(C, conflits, 0.80)
        x = rechercheLocaleVND(C, conflits, x)
        meilleur = max(meilleur, dot(C, x))
    end
    return meilleur
end

function execution_aco4(C, conflits, rng)
    r = acoSPP(C, conflits; iterations=LOTS_PAR_EXECUTION4,
               fourmis=LOT_ACO4, p_roulette=0.75,
               budgetSecondes=nothing, rng=rng, retention=0.90, depot=0.10,
               phi_min=0.05, phi_max=2.0, patience=8, perturber=true,
               ameliorer=rechercheLocaleVND)
    return r.z
end

function compter4(executer::F, fenetre_ns::UInt64) where {F}
    nombre = 0
    debut = time_ns()
    while time_ns() - debut < fenetre_ns
        executer()
        time_ns() - debut <= fenetre_ns || break
        nombre += 1
    end
    return nombre
end

function fenetre4(methode, C, conflits, graine, duree)
    if methode == :ACO
        rng = MersenneTwister(graine)
        return compter4(() -> execution_aco4(C, conflits, rng), duree)
    end
    return compter4(() -> execution_grasp4(C, conflits), duree)
end

function main_test4()
    noms = isempty(ARGS) ? INSTANCES_TEST4 : ARGS
    chemins = unique(chemin_test4.(noms))
    open(joinpath(@__DIR__, "expérience_4.txt"), "w") do rapport
        function ligne(texte)
            println(stdout, texte)
            println(rapport, texte)
            flush(rapport)
        end
        ligne("Test 4 : combien d'exécutions complètes en une seconde ?")
        ligne("Fenêtre : 1 seconde par méthode | Répétitions : $REPETITIONS_TEST4")
        ligne("Une exécution GRASP : $CONSTRUCTIONS_GRASP4 constructions + VND (alpha = 0.80).")
        ligne("Une exécution ACO : un appel indépendant, $LOTS_PAR_EXECUTION4 lots de $LOT_ACO4 fourmis + VND (p_roulette = 0.75).")
        ligne("L'initialisation interne du solveur est incluse ; un appel terminé après 1 s ne compte pas.")
        ligne("Hors mesure : chargement, conflits, échauffement, écriture du rapport.")
        liste = (:GRASP, :ACO)
        totaux = Dict(m => Int[] for m in liste)
        function resume(titre, mesures)
            ligne(titre)
            ligne("Méthode   fenêtres    min / s    moyenne / s    max / s")
            for m in liste
                ns = mesures[m]
                ligne(@sprintf("%-7s %10d %10d %14.2f %10d",
                               string(m), length(ns), minimum(ns), mean(ns), maximum(ns)))
            end
        end
        for chemin in chemins
            C, A = loadSPP(chemin)
            conflits = trouverConflits(A)
            ligne("\nInstance : $(basename(chemin))")
            for m in liste
                fenetre4(m, C, conflits, 0, UInt64(100_000_000))
            end
            mesures = Dict(m => Int[] for m in liste)
            for i in 1:REPETITIONS_TEST4
                for m in (isodd(i) ? liste : reverse(liste))
                    graine = m == :ACO ? rand(RandomDevice(), 1:1_000_000_000) : 0
                    n = fenetre4(m, C, conflits, graine, FENETRE_NS)
                    push!(mesures[m], n)
                    push!(totaux[m], n)
                    ligne(@sprintf("Essai %2d | %-5s | %d exécution(s) complète(s) en 1 s | graine ACO %s",
                                   i, string(m), n, m == :ACO ? string(graine) : "-"))
                end
            end
            resume("Bilan de $(basename(chemin))", mesures)
        end
        resume("\nBilan global sur $(length(chemins)) instance(s)", totaux)
    end
end

main_test4()
