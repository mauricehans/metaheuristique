using JuMP, Random, LinearAlgebra, Printf, Plots

include("loadSPP.jl")
include("setSPP.jl")
include("aco.jl")

const TAILLES_LOT = (2, 32)
const BUDGET = 2.0
const P_ROULETTE = 0.75
const RETENTION = 0.8
const PATIENCE = 8

function diagnostic(C, conflits, taille, graine, budget, colonnes)
    rng = MersenneTwister(graine)
    phi = ones(length(C))
    suivi = NamedTuple[]

    debut = time_ns()
    temps() = (time_ns() - debut) / 1e9

    # Solution de départ : glouton, puis VND.
    x_initial = construireSolutionInitiale(C, conflits)
    y_initial = rechercheLocaleVND(C, conflits, x_initial)
    z_initial = dot(C, y_initial)
    z_global = z_initial
    z_delai = temps() <= budget ? z_initial : missing

    lot = 0
    nb_fourmis = 0
    lots_complets = 0
    stagnation = 0
    nb_perturbations = 0

    while temps() < budget
        z_avant_lot = z_global
        gagnant = nothing
        z_lot = typemin(Int)
        fourmis_lot = 0

        for _ in 1:taille
            temps() >= budget && break

            x = construireFourmi(C, conflits, phi, P_ROULETTE, rng)
            y = rechercheLocaleVND(C, conflits, x)
            z = dot(C, y)
            fin_fourmi = temps()

            fourmis_lot += 1
            nb_fourmis += 1

            if gagnant === nothing || z > z_lot
                gagnant = y
                z_lot = z
            end

            z_global = max(z_global, z)

            if fin_fourmi <= budget
                z_delai = ismissing(z_delai) ? z : max(z_delai, z)
            end
        end

        gagnant === nothing && break

        lot += 1
        complet = fourmis_lot == taille
        lots_complets += complet

        # On copie seulement les valeurs des colonnes suivies.
        phi_avant = phi[colonnes]

        phi .*= RETENTION
        phi[gagnant] .+= 1.0 - RETENTION

        phi_depot = phi[colonnes]

        stagnation = z_global > z_avant_lot ? 0 : stagnation + 1
        perturbation = stagnation >= PATIENCE

        if perturbation
            phi .= 0.5 .* phi .+ 0.5
            stagnation = 0
            nb_perturbations += 1
        end

        t_lot = temps()

        for (i, j) in enumerate(colonnes)
            push!(suivi, (
                lot = lot,
                temps_s = t_lot,
                fourmis = nb_fourmis,
                fourmis_lot = fourmis_lot,
                lot_complet = complet,
                colonne = j,
                renforcee = gagnant[j],
                perturbation = perturbation,
                avant = phi_avant[i],
                apres_depot = phi_depot[i],
                valeur_finale = phi[j],
                z_lot = z_lot,
                z_global = z_global,
            ))
        end
    end

    return (; suivi, nb_fourmis, lots_complets, nb_perturbations,
            z_initial, z_delai, z_global, temps_total=temps())
end

function tracer_pheromones(resultats, colonnes, instance, graine, fichier)
    xmax = max(1, maximum(r.nb_fourmis for r in resultats))
    ymax = 1.0

    for r in resultats, ligne in r.suivi
        ymax = max(ymax, ligne.apres_depot, ligne.valeur_finale)
    end

    couleurs = palette(:tab10, length(colonnes))
    panneaux = []

    for (taille, r) in zip(TAILLES_LOT, resultats)
        p = plot(
            title = "$(basename(instance)) — graine $graine — lot de $taille",
            xlabel = "Nombre cumulé de fourmis",
            ylabel = "Phéromone",
            xlims = (0, xmax),
            ylims = (0, 1.05 * ymax),
            legend = :outerright,
        )

        for (i, j) in enumerate(colonnes)
            lignes = filter(l -> l.colonne == j, r.suivi)
            couleur = couleurs[i]

            # Toutes les phéromones commencent à 1.
            x = vcat(0, [l.fourmis for l in lignes])
            y = vcat(1.0, [l.valeur_finale for l in lignes])

            # Prolonge la dernière valeur jusqu'à la fin du panneau
            # uniquement si le dernier point correspond à xmax.
            plot!(p, x, y;
                seriestype = :steppost,
                color = couleur,
                linewidth = 2,
                label = "Colonne $j",
            )

            # Le point final rend visible la dernière mise à jour,
            # même si aucun échelon ne la suit.
            if !isempty(lignes)
                scatter!(p, [x[end]], [y[end]];
                    color = couleur, markersize = 3, label = "")
            end

            # Losange : valeur après dépôt, juste avant perturbation.
            pert = filter(l -> l.perturbation, lignes)
            if !isempty(pert)
                scatter!(p,
                    [l.fourmis for l in pert],
                    [l.apres_depot for l in pert];
                    color = couleur,
                    markershape = :diamond,
                    markersize = 4,
                    label = "",
                )
            end
        end

        push!(panneaux, p)
    end

    fig = plot(panneaux...; layout=(2, 1), size=(1100, 780))
    savefig(fig, fichier)
end

function ecrire_csv(resultats, fichier)
    open(fichier, "w") do io
        println(io,
            "taille_lot,lot,temps_s,fourmis_cumulees,fourmis_lot," *
            "lot_complet,colonne,renforcee,perturbation,avant," *
            "apres_depot,valeur_finale,z_lot,z_global"
        )

        for (taille, r) in zip(TAILLES_LOT, resultats), l in r.suivi
            println(io, join((
                taille, l.lot, l.temps_s, l.fourmis, l.fourmis_lot,
                l.lot_complet, l.colonne, l.renforcee, l.perturbation,
                l.avant, l.apres_depot, l.valeur_finale, l.z_lot, l.z_global,
            ), ','))
        end
    end
end

function main()
    length(ARGS) >= 3 || error(
        "Usage : julia test_pheromones.jl instance.dat graine colonne1 [colonne2 ...]"
    )

    instance = ARGS[1]
    graine = parse(Int, ARGS[2])
    colonnes = unique(parse.(Int, ARGS[3:end]))

    chemin = isfile(instance) ? instance : joinpath(@__DIR__, "Data", instance)
    isfile(chemin) || error("Instance introuvable : $chemin")

    C, A = loadSPP(chemin)
    conflits = trouverConflits(A)

    all(j -> 1 <= j <= length(C), colonnes) ||
        error("Les indices de colonnes doivent être entre 1 et $(length(C)).")

    # Échauffement hors mesure. Chaque essai repart ensuite de zéro :
    # nouveau générateur aléatoire et phéromones à 1.
    for taille in TAILLES_LOT
        diagnostic(C, conflits, taille, graine, 0.3, colonnes)
    end

    resultats = [
        diagnostic(C, conflits, taille, graine, BUDGET, colonnes)
        for taille in TAILLES_LOT
    ]

    for (taille, r) in zip(TAILLES_LOT, resultats)
        @printf(
            "Lot %2d | initial après VND : %d | à 2 s : %s | retour : %d | fourmis : %d | lots complets : %d | perturbations : %d | %.3f s\n",
            taille, r.z_initial, string(r.z_delai), r.z_global,
            r.nb_fourmis, r.lots_complets, r.nb_perturbations, r.temps_total
        )
    end
    nom = splitext(basename(chemin))[1]
    base = joinpath(@__DIR__, "pheromones_$(nom)_graine$(graine)")

    ecrire_csv(resultats, base * ".csv")
    tracer_pheromones(resultats, colonnes, chemin, graine, base * ".png")

    println("Graphique : ", base * ".png")
    println("Données   : ", base * ".csv")
end

main()