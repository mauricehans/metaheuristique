# Usage : julia test4.jl [instance1.dat instance2.dat ...]
using JuMP, LinearAlgebra, Random, Statistics, Printf
include(joinpath(@__DIR__, "loadSPP.jl"))
include(joinpath(@__DIR__, "setSPP.jl"))
include(joinpath(@__DIR__, "aco.jl"))

const FENETRE_NS = UInt64(1_000_000_000)
const LOT_ACO4 = 32
const REPETITIONS_TEST4 = 10
const ALPHA_GRASP4 = 0.80
const P_ROULETTE_ACO4 = 0.75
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

function fenetre_grasp4(C, conflits, graine, fenetre_ns)
    Random.seed!(graine)
    executions = 0
    constructions = 0
    vnd = 0
    debut = time_ns()

    while time_ns() - debut < fenetre_ns
        x = construireSolutionGRASP(C, conflits, ALPHA_GRASP4)
        x = rechercheLocaleVND(C, conflits, x)
        if time_ns() - debut <= fenetre_ns
            executions += 1
            constructions += 1
            vnd += 1
        else
            break
        end
    end

    return (; executions=executions, constructions=constructions, vnd=vnd,
            temps=(time_ns() - debut) / 1e9)
end

function fenetre_aco4(C, conflits, graine, fenetre_ns)
    duree = fenetre_ns / 1e9
    r = acoSPP(C, conflits;
        fourmis=LOT_ACO4, p_roulette=P_ROULETTE_ACO4,
        budgetSecondes=duree, rng=MersenneTwister(graine),
        retention=0.90, depot=0.10, phi_min=0.05, phi_max=2.0,
        patience=8, perturber=true, ameliorer=rechercheLocaleVND)

    return (; executions=r.nbLots, constructions=r.nbFourmis, vnd=r.nbVND,
            temps=r.tempsSecondes)
end

function fenetre4(methode, C, conflits, graine, fenetre_ns=FENETRE_NS)
    if methode == :ACO
        return fenetre_aco4(C, conflits, graine, fenetre_ns)
    end
    return fenetre_grasp4(C, conflits, graine, fenetre_ns)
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
        ligne("Expérience 4 : débit de construction sur 1 seconde")
        ligne("GRASP : une exécution = une construction + un VND (alpha = $ALPHA_GRASP4)")
        ligne("ACO : une exécution = un lot complet de $LOT_ACO4 fourmis + un VND sur sa meilleure solution")
        ligne("ACO : p_roulette = $P_ROULETTE_ACO4")
        ligne("Fenêtre : 1 seconde par méthode | Répétitions : $REPETITIONS_TEST4")
        ligne("Pour ACO, le compteur VND compte les appels complétés sur la meilleure fourmi du lot")
        ligne("Hors mesure : chargement des données, échauffement et écriture du rapport")
        liste = (:GRASP, :ACO)
        totaux = Dict(m => NamedTuple[] for m in liste)
        function resume(titre, mesures)
            ligne(titre)
            ligne(@sprintf("%-7s | %12s | %34s | %28s | %8s",
                           "méthode", "répétitions",
                           "exécutions/s min / moy / max",
                           "constructions/fourmis moy.",
                           "VND/s moy."))
            for m in liste
                ns = mesures[m]
                executions = [r.executions for r in ns]
                constructions = [r.constructions for r in ns]
                vnd = [r.vnd for r in ns]
                ligne(@sprintf("%-7s | %12d | %10d / %8.2f / %10d | %28.2f | %8.2f",
                               string(m), length(ns),
                               minimum(executions), mean(executions), maximum(executions),
                               mean(constructions), mean(vnd)))
            end
        end
        for chemin in chemins
            C, A = loadSPP(chemin)
            conflits = trouverConflits(A)
            ligne("\nInstance : $(basename(chemin))")
            fenetre4(:GRASP, C, conflits, 0, UInt64(100_000_000))
            fenetre4(:ACO, C, conflits, 0, UInt64(100_000_000))
            mesures = Dict(m => NamedTuple[] for m in liste)
            for i in 1:REPETITIONS_TEST4
                for m in (isodd(i) ? liste : reverse(liste))
                    graine = m == :ACO ? rand(RandomDevice(), 1:1_000_000_000) : 0
                    r = fenetre4(m, C, conflits, graine)
                    push!(mesures[m], r)
                    push!(totaux[m], r)
                end
            end
            resume("Bilan de $(basename(chemin))", mesures)
        end
        resume("\nBilan global sur $(length(chemins)) instance(s)", totaux)
    end
end

main_test4()
