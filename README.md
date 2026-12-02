# EI3 — Comparaison de GRASP et ACO pour le Set Packing Problem

**Auteurs :** Noah Cabaret et Maurice Ngome Obiang  
**Année académique :** 2026–2027

## Objectif

Ce projet compare deux métaheuristiques pour le *Set Packing Problem* (SPP) : sélectionner des colonnes de façon à maximiser leur profit total, sans sélectionner deux colonnes qui couvrent une même ligne.

- **GRASP + VND** : constructions gloutonnes randomisées, chacune suivie d'une recherche locale VND. La comparaison utilise GRASP en version séquentielle.
- **ACO + VND** : constructions par colonies de fourmis. Chaque fourmi met à jour les phéromones après sa construction. À la fin d'un lot, la meilleure solution brute du lot est améliorée par VND si le budget le permet.

Les deux méthodes réutilisent les mêmes listes de conflits et la même procédure de recherche locale. Les tests 1 et 2 règlent l'ACO ; les tests 3 et 4 comparent les deux méthodes selon des critères différents.

## Réglages de l’ACO

Pour personnaliser une exécution, on peut principalement modifier
deux paramètres dans l’appel à `acoSPP` dans `main_aco.jl` :

- `rng = MersenneTwister(1)` : fixe la graine utilisée pour les choix
  aléatoires. Changez `1` pour essayer une autre graine.
- `fourmis = 32` : fixe le nombre de fourmis par lot. Par exemple,
  `fourmis = 16` permet de tester des lots plus petits.

Les autres paramètres peuvent être laissés tels quels pour un premier
essai. Ces réglages se modifient dans le code, pas dans la commande
de lancement.

## Organisation des fichiers

```text
README.md
loadSPP.jl       # Chargement d'une instance SPP
setSPP.jl        # Conflits, constructions gloutonne et GRASP, recherche VND
aco.jl           # Construction d'une fourmi et solveur ACO
test1.jl         # Influence de la probabilité de roulette
test2.jl         # Influence du nombre de fourmis par lot
test3.jl         # Comparaison des scores de GRASP et d'ACO
test4.jl         # Comparaison du nombre de blocs terminés en une seconde
Data/            # Emplacement conseillé pour les instances .dat
```



Sans argument, les quatre tests utilisent les mêmes cinq instances :

pb_500rnd0100.dat
pb_1000rnd0100.dat
pb_1000rnd0800.dat
pb_2000rnd0100.dat
pb_2000rnd0800.dat


## Exécuter les tests

Lancez les scripts depuis un terminal, dans le dossier du projet. Exécutez-les séparément pour éviter que les benchmarks se disputent le temps de calcul.

```sh
julia --project=. test1.jl
julia --project=. test2.jl
julia --project=. test3.jl
julia --project=. test4.jl
```

Pour faire un premier essai sur une seule instance :

```sh
julia --project=. test1.jl  pb_500rnd0100.dat
julia --project=. test2.jl pb_500rnd0100.dat
julia --project=. test3.jl pb_500rnd0100.dat
julia --project=. test4.jl pb_500rnd0100.dat
```

**Attention :** pour `test1.jl`, le premier argument, s'il est fourni, doit être la taille du lot. Les noms ou chemins d'instances viennent ensuite. Pour `test2.jl`, `test3.jl` et `test4.jl`, tous les arguments sont des noms ou chemins d'instances. Pour un chemin qui contient des espaces, utilisez des guillemets.

```sh
julia --project=. test1.jl 16
julia --project=. test3.jl pb_500rnd0100.dat pb_1000rnd0800.dat
```

La première commande teste les probabilités de roulette avec des lots de 16 fourmis sur les cinq instances par défaut. La seconde compare les deux méthodes sur les deux instances indiquées.

## Protocole des quatre tests

| Script | Paramètres et répétitions | Mesure principale |
|---|---|---|
| `test1.jl` | Roulette : `0.00`, `0.25`, `0.50`, `0.75`, `1.00`. Lot de 8 par défaut, graines `1` à `5`, budget nominal de 0,50 s. | Écart moyen au meilleur score observé et somme des rangs sur les maxima. |
| `test2.jl` | Lots de `1`, `2`, `4`, `8`, `16`, `32`, `64` et `128` fourmis. Roulette à `0.75`, graines `1` à `5`, budget nominal de 0,50 s. | Qualité du score retourné selon la taille du lot. Le script relève aussi le nombre de fourmis et de lots complets. |
| `test3.jl` | GRASP avec `alpha = 0.80` ; ACO avec `p_roulette = 0.75` et des lots de 32. Vingt essais par méthode et par instance, budget nominal de 0,50 s. | Score au retour et temps réel. |
| `test4.jl` | Mêmes réglages de GRASP et de roulette. Vingt fenêtres d'une seconde par méthode et par instance. | Nombre de blocs complets terminés avant l'échéance. |

### Lire les indicateurs

- **Référence observée** : meilleur score obtenu sur une instance parmi tous les essais du test. Ce n'est pas un optimum certifié. La référence est recalculée pour chaque test.
- **Écart moyen** : écart relatif à cette référence, exprimé en pourcentage. Il est moyenné sur les répétitions, puis sur les instances, avec le même poids pour chacune. Un écart plus faible est meilleur.
- **Somme des rangs sur les maxima** (tests 1 et 2) : sur chaque instance, on classe les réglages selon leur meilleur score sur les cinq graines. Les ex æquo reçoivent la moyenne des places occupées. On additionne ensuite les rangs de chaque réglage sur les instances. Une somme plus faible est meilleure, mais elle ne dit pas à quelle fréquence les maxima sont atteints.
- **Temps réel** (test 3) : une construction ou un VND déjà lancé peut finir après l'échéance. Le score est donc mesuré au retour du solveur, pas exactement à 0,500 s.
- **Blocs complets** (test 4) : un bloc GRASP comprend 64 constructions suivies chacune d'un VND. Un bloc ACO comprend un nouvel appel au solveur, avec réinitialisation des phéromones, glouton initial, puis deux lots de 32 fourmis et un VND par lot. Un bloc terminé après une seconde n'est pas compté, même si certaines de ses constructions ont été terminées à temps. Ce test ne compare ni les scores ni le temps nécessaire pour atteindre un même score.

## Fichiers de sortie

Chaque script affiche ses résultats dans le terminal et écrit un compte rendu texte à côté du script. Les tests 1 à 3 produisent aussi des CSV séparés par des points-virgules (`;`).

| Test | Compte rendu texte | Dossier et fichiers CSV |
|---|---|---|
| 1 | `expérience_1.txt` | `resultats_p_roulette_lot8_0p5s/` par défaut : `essais.csv`, `resume.csv`, `classement_rangs.csv` |
| 2 | `expérience_2.txt` | `resultats_test2_nouvel_aco_0p5s/` : `essais.csv`, `resume.csv`, `classement_rangs.csv` |
| 3 | `expérience_3.txt` | `resultats_test3_0p5s/campagne_…/` : `essais.csv`, `resume_instances.csv`, `bilan_global.csv` |
| 4 | `expérience_4.txt` | Aucun CSV dans la version actuelle. Les résultats par fenêtre et les bilans figurent dans le compte rendu. |

Les comptes rendus texte sont remplacés à chaque lancement. Les CSV des tests 1 et 2 sont également remplacés si le dossier de sortie est le même. Le test 3 crée un nouveau dossier `campagne_…` à chaque lancement. Copiez les résultats de référence avant de lancer un essai sur une seule instance si vous souhaitez conserver les sorties précédentes.

## Résultats de la campagne du rapport

| Test | Résultat principal |
|---|---|
| 1 | `p_roulette = 0.75` arrive premier sur les deux critères : 3,354 % d'écart moyen et 9,5 pour la somme des rangs sur les maxima. |
| 2 | Le lot de 32 arrive premier sur les maxima (15,5) et est retenu pour la comparaison. Le lot de 16 donne le plus faible écart moyen : 2,652 %, contre 3,676 % pour le lot de 32. |
| 3 | GRASP obtient un meilleur score moyen sur quatre instances sur cinq. L'écart moyen global vaut 1,393 % pour GRASP contre 3,306 % pour ACO. Sur `pb_1000rnd0800.dat`, ACO obtient à la fois une meilleure moyenne et un meilleur maximum (171 contre 169). |
| 4 | ACO termine en moyenne 15,07 blocs par seconde, contre 5,02 pour GRASP. Cela mesure le débit des blocs définis par le protocole, pas la vitesse à laquelle une méthode atteint un score donné. |

