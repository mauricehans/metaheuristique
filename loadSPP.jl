# --------------------------------------------------------------------------- #
# Loading an instance of SPP (format: OR-library)

function loadSPP(fname)
    open(fname, "r") do fichier
        # La premiere ligne contient le nombre de contraintes et de variables.
        dimensions = split(readline(fichier))
        m = parse(Int, dimensions[1])
        n = parse(Int, dimensions[2])

        # La deuxieme ligne contient la valeur de chaque variable.
        C = Int[]
        for valeur in split(readline(fichier))
            push!(C, parse(Int, valeur))
        end

        # Chaque contrainte est decrite par son nombre d'elements puis leurs indices.
        A = zeros(Int, m, n)
        for i in 1:m
            nombreElements = parse(Int, readline(fichier))
            indices = split(readline(fichier))
            if length(indices) != nombreElements
                error("Nombre d'indices incorrect dans la contrainte $i de $fname.")
            end
            for valeur in indices
                indice = parse(Int, valeur)
                A[i, indice] = 1
            end
        end

        return C, A
    end
end
