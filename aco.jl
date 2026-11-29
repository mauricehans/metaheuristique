using Random, LinearAlgebra

function construireFourmi(C, conflits, phi, p_roulette, rng)
    x = falses(length(C))
    dispo = trues(length(C))
    while any(dispo)
        js = findall(dispo)
        poids = [phi[j] * C[j] / (1 + count(k -> dispo[k], conflits[j])) for j in js]
        if rand(rng) < p_roulette
            cumul = cumsum(poids)
            if cumul[end] > 0
                i = searchsortedlast(cumul, rand(rng) * cumul[end]) + 1
                j = js[min(i, length(js))]
            else
                j = rand(rng, js)
            end
        else
            j = js[argmax(poids)]
        end
        x[j] = true
        dispo[j] = false
        dispo[conflits[j]] .= false
    end
    return x
end

function acoSPP(C, conflits; iterations=20, fourmis=15, retention=0.8,
                patience=8, perturber=true, rng=MersenneTwister(42))
    @assert iterations > 0 && fourmis > 0 && 0 < retention < 1 && patience > 0
    @assert all(>=(0), C) "Cette version suppose des profits non negatifs."
    phi = ones(length(C))
    xbest = rechercheLocale11(C, conflits, construireSolutionInitiale(C, conflits))
    zbest = dot(C, xbest)
    historique = Int[]
    stagnation = 0
    for t in 1:iterations
        progression = (t-1)/max(1, iterations-1)
        ziter = -Inf
        xiter = falses(length(C))
        for a in 1:fourmis
            exploitation = progression >= 0.75 && a == 1
            x = construireFourmi(C, conflits, phi, exploitation ? 0.0 : 1-progression, rng)
            x = rechercheLocale11(C, conflits, x)
            z = dot(C, x)
            if z > ziter
                xiter, ziter = x, z
            end
        end
        phi .*= retention
        phi[xiter] .+= 1-retention
        if ziter > zbest
            xbest, zbest = xiter, ziter
            stagnation = 0
        else
            stagnation += 1
        end
        if perturber && stagnation >= patience
            phi .= 0.5 .* phi .+ 0.5
            stagnation = 0
        end
        push!(historique, zbest)
    end
    return (; x=xbest, z=zbest, historique)
end
