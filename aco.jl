using Random, LinearAlgebra

function construireFourmi(C, conflits, phi, p_roulette, rng)
    n = length(C)
    x = falses(n)
    dispo = trues(n)
    nbConflitsActifs = length.(conflits)

    candidates = Int[]
    poidsCumules = Float64[]
    aDesactiver = Int[]

    while true
        empty!(candidates)
        empty!(poidsCumules)

        meilleur = 0
        meilleurPoids = -Inf
        total = 0.0

        for j in 1:n
            dispo[j] || continue

            poids = phi[j] * (C[j] / (1 + nbConflitsActifs[j]))
            total += poids
            push!(candidates, j)
            push!(poidsCumules, total)

            if poids > meilleurPoids
                meilleur = j
                meilleurPoids = poids
            end
        end

        isempty(candidates) && break

        if rand(rng) < p_roulette
            if total > 0
                tirage = rand(rng) * total
                i = searchsortedlast(poidsCumules, tirage) + 1
                j = candidates[min(i, length(candidates))]
            else
                j = rand(rng, candidates)
            end
        else
            j = meilleur
        end

        x[j] = true

        empty!(aDesactiver)
        push!(aDesactiver, j)
        dispo[j] = false

        for k in conflits[j]
            if dispo[k]
                dispo[k] = false
                push!(aDesactiver, k)
            end
        end

        for k in aDesactiver
            for voisin in conflits[k]
                if dispo[voisin]
                    nbConflitsActifs[voisin] -= 1
                end
            end
        end
    end

    return x
end

function acoSPP(C, conflits;
                iterations::Int=20,
                fourmis::Int=32,
                retention::Float64=0.90,
                depot::Float64=0.10,
                phi_min::Float64=0.05,
                phi_max::Float64=2.0,
                patience::Int=8,
                perturber::Bool=true,
                p_roulette::Union{Nothing,Real}=0.75,
                rng=MersenneTwister(42),
                ameliorer=rechercheLocaleVND,
                suivi = nothing,
                budgetSecondes::Union{Nothing,Real}=nothing)

    debut_suivi_ns = time_ns()
    @assert iterations > 0 && fourmis > 0 && patience > 0
    @assert 0 < retention < 1
    @assert isfinite(depot) && depot > 0
    @assert 0 < phi_min <= 1 <= phi_max && isfinite(phi_max)
    @assert all(c -> c >= 0, C) "Cette version suppose des profits non négatifs."

    if p_roulette !== nothing
        @assert 0 <= p_roulette <= 1
    end

    if budgetSecondes !== nothing
        @assert isfinite(budgetSecondes) && budgetSecondes > 0
    end

    debut = time_ns()
    ecoule() = (time_ns() - debut) / 1e9

    phi = ones(length(C))

    # solution de départ sans VND
    xbest = construireSolutionInitiale(C, conflits)
    zbest = dot(C, xbest)

    historique = [zbest]
    stagnation = 0
    nbFourmis = 0
    nbLots = 0
    nbVND = 0
    t = 0

    # à budget fixé le temps remplace la limite d'itérations
    while budgetSecondes === nothing ? t < iterations : ecoule() < budgetSecondes
        t += 1
        nbLots += 1
        meilleurLot = nothing
        zLot = zbest
        zAvantLot = zbest

        for a in 1:fourmis
            temps = ecoule()
            if budgetSecondes !== nothing && temps >= budgetSecondes
                break
            end

            # sans p_roulette fixé on conserve le calendrier d'origine
            if p_roulette === nothing
                progression = if budgetSecondes === nothing
                    (t - 1) / max(1, iterations - 1)
                else
                    clamp(temps / budgetSecondes, 0.0, 1.0)
                end

                exploitation = progression >= 0.75 && a == 1
                p = exploitation ? 0.0 : 1.0 - progression
            else
                p = p_roulette
            end

            #construction brute, aucun VND dans la boucle des fourmis
            x = construireFourmi(C, conflits, phi, p, rng)
            z = dot(C, x)
            nbFourmis += 1

            if meilleurLot === nothing || z > zLot
                meilleurLot, zLot = x, z
            end

            # mise à jour immédiate, avant la construction suivante
            for j in eachindex(phi)
                if x[j]
                    phi[j] = min(phi_max, phi[j] + depot)
                else
                    phi[j] = max(phi_min, retention * phi[j])
                end
            end
        end

        # aucune fourmi n'a construit de solution dans ce lot
        meilleurLot === nothing && break

        #  conserve la meilleure solution brute
        if zLot > zbest
            xbest, zbest = meilleurLot, zLot
        end

        # au plus un VND par lot sur la meilleure construction brute
        #si le budget est déjà épuisé, on garde le résultat brut
        if budgetSecondes === nothing || ecoule() < budgetSecondes
            xAmeliore = ameliorer(C, conflits, copy(meilleurLot))
            zAmeliore = dot(C, xAmeliore)
            nbVND += 1

            if zAmeliore > zbest
                xbest, zbest = xAmeliore, zAmeliore
            end
        end

        # pas de second dépôt après le VND
        stagnation = zbest > zAvantLot ? 0 : stagnation + 1

        if perturber && stagnation >= patience
            phi .= 0.5 .* phi .+ 0.5
            stagnation = 0
        end

        push!(historique, zbest)
    end

    return (; x=xbest, z=zbest, historique, nbFourmis, nbLots, nbVND,
            tempsSecondes=ecoule())
end