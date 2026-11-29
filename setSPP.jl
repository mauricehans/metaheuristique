
function trouverConflits(A)
  m, n = size(A)
  conflits = [BitSet() for _ in 1:n]
  colonnesParLigne = [Int[] for _ in 1:m]

  for j in 1:n
    for i in 1:m
      if A[i, j] != 0
        push!(colonnesParLigne[i], j)
      end
    end
  end

  for colonnesLigne in colonnesParLigne
    for position1 in 1:(length(colonnesLigne) - 1)
      for position2 in (position1 + 1):length(colonnesLigne)
        colonne1 = colonnesLigne[position1]
        colonne2 = colonnesLigne[position2]
        push!(conflits[colonne1], colonne2)
        push!(conflits[colonne2], colonne1)
      end
    end
  end

  return conflits
end

function construireSolutionInitiale(C, conflits)
  n = length(C)
  x = falses(n)
  candidates = trues(n)

  while any(candidates)
    meilleureColonne = 0
    meilleurScore = -Inf

    for j in 1:n
      if candidates[j]
        nbConflitsRestants = 0
        for k in conflits[j]
          if candidates[k]
            nbConflitsRestants += 1
          end
        end
        score = C[j] / (1 + nbConflitsRestants)
        if score > meilleurScore
          meilleureColonne = j
          meilleurScore = score
        end
      end
    end

    x[meilleureColonne] = true
    candidates[meilleureColonne] = false
    for k in conflits[meilleureColonne]
      candidates[k] = false
    end
  end

  return x
end

function construireSolutionGRASP(C, conflits, alpha)
  if alpha < 0 || alpha > 1
    error("alpha doit etre compris entre 0 et 1")
  end

  n = length(C)
  x = falses(n)
  candidates = trues(n)
  scores = zeros(Float64, n)

  while any(candidates)
    meilleurScore = -Inf
    pireScore = Inf

    for j in 1:n
      if candidates[j]
        nbConflitsRestants = 0
        for k in conflits[j]
          if candidates[k]
            nbConflitsRestants += 1
          end
        end
        scores[j] = C[j] / (1 + nbConflitsRestants)
        if scores[j] > meilleurScore
          meilleurScore = scores[j]
        end
        if scores[j] < pireScore
          pireScore = scores[j]
        end
      end
    end

    seuilRCL = if alpha == 0
      pireScore
    elseif alpha == 1
      meilleurScore
    else
      pireScore + alpha * (meilleurScore - pireScore)
    end
    listeRestreinte = Int[]
    for j in 1:n
      if candidates[j] && scores[j] >= seuilRCL
        push!(listeRestreinte, j)
      end
    end

    rangAleatoire = rand(1:length(listeRestreinte))
    meilleureColonne = listeRestreinte[rangAleatoire]
    x[meilleureColonne] = true
    candidates[meilleureColonne] = false
    for k in conflits[meilleureColonne]
      candidates[k] = false
    end
  end

  return x
end

function rechercheLocale11(C, conflits, x)
  solution = copy(x)
  n = length(C)

  while true
    amelioration = false
    for q in 1:n
      if solution[q]
        continue
      end

      nbConflitsSelectionnes = 0
      colonneARemplacer = 0
      for k in conflits[q]
        if solution[k]
          nbConflitsSelectionnes += 1
          colonneARemplacer = k
          if nbConflitsSelectionnes > 1
            break
          end
        end
      end

      if nbConflitsSelectionnes > 1
        continue
      end

      if nbConflitsSelectionnes == 1 && C[q] > C[colonneARemplacer]
        solution[colonneARemplacer] = false
        solution[q] = true
        amelioration = true
        break
      end
    end

    if !amelioration
      break
    end
  end

  return solution
end

function rechercheLocale01(C, conflits, x)
  solution = copy(x)
  n = length(C)

  for q in 1:n
    if solution[q] || C[q] <= 0
      continue
    end

    aucunConflit = true
    for k in conflits[q]
      if solution[k]
        aucunConflit = false
        break
      end
    end

    if aucunConflit
      solution[q] = true
      return solution
    end
  end

  return solution
end

function rechercheLocale21(C, conflits, x)
  n = length(C)

  for q in 1:n
    if x[q]
      continue
    end

    nbConflitsSelectionnes = 0
    colonneARetirer1 = 0
    colonneARetirer2 = 0
    for k in conflits[q]
      if x[k]
        nbConflitsSelectionnes += 1
        if nbConflitsSelectionnes == 1
          colonneARetirer1 = k
        elseif nbConflitsSelectionnes == 2
          colonneARetirer2 = k
        else
          break
        end
      end
    end

    if nbConflitsSelectionnes == 2 && C[q] > C[colonneARetirer1] + C[colonneARetirer2]
      solution = copy(x)
      solution[colonneARetirer1] = false
      solution[colonneARetirer2] = false
      solution[q] = true
      return solution
    end
  end

  return copy(x)
end

function rechercheLocaleVND(C, conflits, x)
  solution = copy(x)

  while true
    nouvelleSolution = rechercheLocale21(C, conflits, solution)
    if nouvelleSolution != solution
      solution = nouvelleSolution
      continue
    end

    nouvelleSolution = rechercheLocale11(C, conflits, solution)
    if nouvelleSolution != solution
      solution = nouvelleSolution
      continue
    end

    nouvelleSolution = rechercheLocale01(C, conflits, solution)
    if nouvelleSolution != solution
      solution = nouvelleSolution
      continue
    end

    return solution
  end
end

function setSPP(C, A)
  m, n = size(A)
  spp = Model()
  @variable(spp, x[1:n], Bin)
  @objective(spp, Max, dot(C, x))
  @constraint(spp , cte[i=1:m], sum(A[i,j] * x[j] for j=1:n) <= 1)
  return spp
end
