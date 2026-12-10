# Travail en cours (2026-12-10)

Notes de reprise. Dossier temporaire : à ne pas fusionner dans `main`.

## 1. PR #159 (`feature/fourier-series-surface`) : à finir d'abord

État : HEAD `ad2ac56`, poussé. Une modification non commitée sur
`examples/TPMS/bitangent_sheet_strut.py` (hauteurs faitps, point d'axe,
docstring longue), sauvegardée dans `bitangent_uncommitted.patch`
(`git apply notes/wip-conformal/bitangent_uncommitted.patch` sur `ad2ac56`).

### Relecture de l'exemple bitangent (théorie, code, documentation)

Confirmé juste :

- l'ajustement de la feuille `g**2 - 0.25` est exact (1e-14) ; l'écart annoncé
  de 0,3 pour `|g| - 0.5` est bon (0,29) ;
- les 100 conditions sont indépendantes (rang 100) ; raccord C1 sur les deux
  plans (sauts ~5e-14) ;
- espace libre `Phi(x, y) (1 + cos 2z)` : une seule valeur par ligne verticale ;
- ruff format, codespell : OK ; exécution 2,6 s ; maillage manifold.

À corriger (pas encore appliqué, en attente du feu vert) :

1. **Nœuds des struts creux** (hérité de faitps). La valeur `-sqrt(3)/2` au
   centre est 1 condition contre 768 points de tube : le champ ajusté vaut
   `+0.0105` au nœud. Le maillage a 9 petites cavités fermées (~176 triangles)
   aux nœuds, plus un fragment de coin. Corrections testées, toutes mauvaises
   (`prototypes/fix_bitangent.py`) : répéter la condition du centre (résidu
   tubes 0,12 à 0,29, struts cassés aux faces), points d'axe à -0,5, harmonique
   2 (valeurs aberrantes). Recommandation : garder l'ajustement faitps et
   documenter le défaut.
2. **Point d'axe de la transition** : il prend `strut(0) = +0.01`, donc le
   strut vertical s'arrête vers z = 0. Imposer `-sqrt(3)/2` à ce point : le
   raccord reste C1, le champ sur l'axe est négatif dès z ~ -pi/4, même nombre
   de morceaux, manifold (variante `baseneg`). Une ligne de code.
3. **Textes inexacts** :
   - « coins » : les 8 points sont en (±1, ±1, ±1), comme dans faitps, pas aux
     coins de la cellule (±pi) ;
   - commentaire sur les hauteurs : `pi/3 <= |h| <= 11 pi/12` ; `|h| = pi` est
     le centre d'une face ;
   - « stays positive (empty) » : seulement une couche sous z = pi/2 ;
   - « solid wall » de faitps : dalle pleine à ~80 % ;
   - « skeletal » -> « struts » ; étape 3 de la docstring trop longue.
4. **LaTeX cassé dans deux exemples voisins** (barres obliques à doubler ;
   ruff ne le voit pas, `examples/` est exclu) :
   - `cylindrical_gyroid_doubling.py` lignes 20, 23 (`\nabla`) et 21 (`\le`) ;
   - `fourier_series_gyroid.py` ligne 13 (`\pm`).
5. Mineur : `np.zeros((1, 3))` défini deux fois (nommer `centre`) ; pic mémoire
   ~860 Mo (`np.where` évalue les trois séries sur 120^3), acceptable.

### Étapes restantes

1. Appliquer les points 2, 3, 4 et 5, relancer l'exemple et les tests.
2. Commit (par Yves).
3. `git merge origin/main` : un seul conflit, `CHANGELOG.md`, lignes de liens
   `[#151]` / `[#159]` : garder les deux, #151 puis #159. L'arbre fusionné a
   été testé : 197 tests passent.
4. Commit, push (par Yves).

## 2. Cellules TPMS orientées, de taille constante : à intégrer dans `Infill`

Nouvelle branche depuis `main`, PR séparé, après #159. Pas de code sans feu
vert : lire `Infill` / `GradedInfill`, proposer nom d'option, paramètres, tests.

### Décisions

- Balayages, tubes, cylindres : coordonnées paramétriques + doublement du
  nombre de cellules par bande (Hermite via `fit_fourier_series`).
- Enveloppes fermées étoilées (sphère) : superball,
  `q = C r d / ||d||_6`, `C = sqrt(pi/4)`, puis gyroïde cartésien de `q`.
  Taille 0,61 à 1,29 L.
- Rejeté : cube-sphère à 6 cartes (théorème de la boule chevelue ; au mieux
  8 arêtes sur 12 se recollent). Voir `prototypes/cubesphere.py`.
- Rejeté : distance signée + tangentes superball sur le lapin (mauvais sur les
  parties fines ou non étoilées). Voir `prototypes/bunny_conformal.py`.

### Méthode générale retenue (enveloppe quelconque)

Carte aux moindres carrés alignée sur la peau
(`prototypes/frame_poisson.py` : `solve_map` ; `prototypes/shear.py` :
`target_shear`) :

1. `w` : distance signée sur une grille régulière ;
   `n = grad(w lissé, sigma = L/2)`, normalisé.
2. Gradients cibles : `grad q_i = e_i + a_i (sign(n_i) n - e_i)`, avec
   `a_i = smoothstep((|n_i| - 2e plus grand |n_j|) / delta)`. Seul l'axe du
   réseau le plus proche de la normale est redirigé.
3. `q` minimise `|grad q - cible|^2` : 3 problèmes de Poisson, conditions de
   Neumann, résolus par DCT-II (`scipy.fft.dctn`), ~3 s pour 6,2 M points.
4. Champ `gyroid(2 pi q / L)`, coupé par l'enveloppe.

Dans une région où l'axe dominant est constant, la cible est intégrable : la
peau est exactement un plan du réseau.

| Cas | Tailles / L (5 %-95 %) | Aspect médian | Angle normale/axe médian |
|---|---|---|---|
| Lapin, cartésien | 1 | 1 | 32° |
| Lapin, delta = 0,4 | 0,85-1,57 | 0,74 | 12° |
| Lapin, delta = 0,2 | 0,82-1,83 | 0,67 | 9° |
| Sphère, delta = 0,4 | 0,86-1,67 | 0,72 | 8° |

Lapin delta = 0,4 : aucun repli, 8 morceaux. Essais moins bons : cible en
rotation complète (0,76-2,4, cellules étirées), itérations ARAP (aucun gain).

Pour relancer : lapin `pyvista.examples.download_bunny()`, échelle 40, centré ;
`bunny_conformal.py` calcule et met en cache `bunny_distance.vti`
(résolution 200), puis `shear.py`. L = 0,6, niveau 0,4.

## 3. Plus ancien, non décidé

- Superball comme mode dédié aux sphères (peut-être remplacé par la carte
  générale).
- Bandes pour `Sweep`.
- #162 : corrections des dépendances optionnelles et commentaire de relecture.
