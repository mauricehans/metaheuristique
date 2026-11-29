# Resolution du Set Packing Problem

Projet Julia pour comparer deux methodes :

- **EI1** : construction gloutonne, puis recherche locale 1-1.
- **EI2** : construction GRASP, puis VND dans l'ordre 2-1, 1-1, 0-1.

## Lancer les experiences

Depuis le repertoire du projet :

```text
julia main.jl EI1
julia main.jl EI2
julia main.jl PARAMETRES
```

EI2 compare les deux methodes avec un budget identique. Pour preciser le budget
en secondes et le nombre de repetitions :

```text
julia main.jl EI2 1 10
```

Le mode `PARAMETRES` teste les valeurs d'alpha de 0,0 a 1,0 par pas de 0,1 sur
cinq tailles d'instance (100 a 2 000 variables, meme densite), puis compare 1,
2, 3 et 5 processus de calcul. Il utilise aussi le budget et le nombre de
repetitions s'ils sont fournis, par exemple `julia main.jl PARAMETRES 1 10`.

Dans GRASP, alpha mesure le niveau de greediness : 0 autorise tous les candidats
dans la liste restreinte et 1 ne garde que ceux avec le meilleur score. L'alpha
actuel pour la comparaison EI2 est defini dans `experiences.jl`.

## Fichiers principaux

- `main.jl` : point d'entree et choix de l'experience.
- `loadSPP.jl` : lecture des instances situees dans `Data/`.
- `setSPP.jl` : conflits, constructions de solutions, recherches locales et
  modele JuMP.
- `experiences.jl` : executions EI1/EI2 et creation des rapports texte.
- `getfname.jl` : utilitaire qui liste les fichiers non caches d'un repertoire.

`experiment.jl` est une ancienne maquette pedagogique : elle genere des valeurs
aleatoires et ne lance pas les algorithmes EI1 ou EI2. Elle n'est pas utilisee
par `main.jl`.
