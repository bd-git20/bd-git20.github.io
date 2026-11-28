---
layout: default
title: Projet 1
---
# Restauration d'images par systèmes linéaires creux

**Débruitage de l'image « cameraman » (256 × 256 = 65 536 inconnues) par régularisation de Tikhonov,
résolu avec des méthodes de Krylov programmées en MATLAB.**

*Mathieu DJOSSOU — Master M1-MISC, EILCO (Université du Littoral Côte d'Opale), 2026-2027*
*Technologies : MATLAB · algèbre linéaire numérique · matrices creuses · méthodes itératives · traitement d'images · LaTeX*

---

## 1. Le problème posé

Une photographie prise avec peu de lumière, ou transmise puis compressée, est **bruitée** : chaque pixel reçoit une petite
erreur aléatoire. On observe l'image dégradée `g` et on veut retrouver l'image nette `u` :

> **g = u + η**  (η : bruit inconnu)

C'est un *problème inverse mal posé* : on ne connaît que la somme de deux inconnues. Il faut une hypothèse sur ce à quoi
ressemble une vraie image. Celle que nous retenons : **dans une photo, deux pixels voisins ont presque la même valeur ; le bruit,
lui, varie de façon désordonnée d'un pixel à l'autre.**

*Figure à placer ici : `fig1_restauration.png` — « Restauration de l'image cameraman : image originale, image bruitée (σ = 0,1) et image restaurée (λ = λ\*) ».*

## 2. De l'idée à l'équation

On cherche l'image `u` qui réalise un compromis entre deux critères :

| Critère | Formule | Sens |
|---|---|---|
| Fidélité aux données | ‖u − g‖² | rester proche de l'image observée |
| Régularité | uᵀ L u | peu de variations entre pixels voisins (L : Laplacien discret) |

> **E(u) = ‖u − g‖² + λ · uᵀ L u**

Le paramètre **λ** dose le lissage : λ trop petit laisse du bruit, λ trop grand donne une image floue.
`E` est strictement convexe : son unique minimum est l'endroit où le gradient s'annule, ce qui donne un **système linéaire** :

> **(I + λ L) u = g**,  soit  **A u = b**  avec  **A = I + λL**  et  **b = g** (l'image bruitée, aplatie)

*Figure : `fig2_role_lambda.png` — « Rôle du paramètre λ : de l'image bruitée à l'image trop lissée ».*

## 3. Interprétation matricielle

- **Vectorisation** : on empile les colonnes de l'image ; le pixel (i, j) devient l'inconnue `k = i + N(j − 1)` (`g(:)` sous MATLAB).
- **Une ligne de A** dit : *chaque pixel restauré est une moyenne pondérée de sa valeur bruitée et de celle de ses 4 voisins* :
  `u_k = (g_k + λ·(somme des 4 voisins)) / (1 + 4λ)`. Les voisins étant eux aussi inconnus, il faut résoudre toutes les équations ensemble.
- **Matrice creuse** : au plus 5 coefficients non nuls par ligne (≈ 326 000 non nuls pour 65 536 × 65 536 cases). Stockée en pleine, elle occuperait ≈ 34 Go ;
  en creux, quelques Mo.
- **Symétrique définie positive** : une solution unique, et le gradient conjugué s'applique.
- **Conditionnement borné** : les valeurs propres de A sont entre 1 et 1 + 8λ, **quelle que soit la taille de l'image** ; le nombre
  d'itérations dépend donc de λ, pas de N.
- **Bords** : image entourée de noir (Dirichlet) ou prolongée par symétrie (bords réfléchis, choisis ici).

*Figure : `fig9_structure.png` — « Structure de la matrice du système (spy) » : cinq diagonales, tout le reste est vide.*

## 4. Résolution

Cinq solveurs, tous donnant la même solution du système, comparés sur le coût :

| Solveur | Principe |
|---|---|
| **Gradient conjugué (CG)** | itératif, pour matrices SPD ; un produit par A à chaque itération — *programmé à la main* |
| **CG préconditionné (Cholesky incomplet)** | moins d'itérations, mais chaque itération coûte plus — *programmé à la main* |
| **BiCG** et **BiCGSTAB** | solveurs pour matrices quelconques — *programmés à la main* |
| **Solveur direct (`A\b`)** | factorisation ; référence |

Critère d'arrêt : résidu relatif ‖r_k‖ ≤ 10⁻⁸ ‖r₀‖. Qualité de l'image mesurée par le **PSNR** (en dB, plus c'est grand, mieux c'est),
distincte de la qualité du **solveur** (résidu, erreur par rapport à A\b, itérations, temps).

## 5. Résultats finaux

> **[À REMPLIR avec TES mesures MATLAB — voir `resultats/` et le journal de la console.]**

**Restauration** — σ = 0,1, λ\* = **[λ\*]** : PSNR **[PSNR bruité] dB → [PSNR restauré] dB** (gain de **[gain] dB**), en **[it] itérations**.
*Figure `fig1_restauration.png`.*

**Choix de λ** — la qualité passe par un maximum, tandis que le coût en itérations augmente toujours avec λ.
*Figure `fig3_psnr_iterations.png` — « Qualité (PSNR) et coût (itérations) en fonction de λ ».*

**Niveau de bruit** — σ = 0,05 / 0,1 / 0,2 : gains de **[g1] / [g2] / [g3] dB**, avec un λ\* qui croît avec le bruit.
*Figure `fig3b_effet_bruit.png`.*

**Comparaison des solveurs** (N = 256, λ = λ\*) :

| Solveur | Itérations | Temps CPU (s) | Temps mur (s) | PSNR (dB) |
|---|---|---|---|---|
| CG | [ ] | [ ] | [ ] | [ ] |
| CG préconditionné | [ ] | [ ] | [ ] | [ ] |
| BiCG | [ ] | [ ] | [ ] | [ ] |
| BiCGSTAB | [ ] | [ ] | [ ] | [ ] |
| Direct (`A\b`) | — | — | [ ] | [ ] |

*Figures `fig4_residus.png` (« Convergence du résidu : CG, CG préconditionné, BiCG et BiCGSTAB ») et `fig5_cout_solveurs.png` (« Temps de calcul et nombre d'itérations par solveur »).*

**Effet de la taille** — nombre d'itérations de CG pour N = 64, 128, 256, 512 : **[ ]** ; temps du gradient conjugué contre solveur direct.
*Figure `fig6_taille.png` — « Influence de la taille de l'image sur le coût du gradient conjugué ».*

**Creux contre plein** (N = 64) — CG en format creux **[ ] fois** plus rapide qu'en format plein ; à N = 256 le format plein est impossible (≈ 34 Go).
*Figure `fig7_sparse_full.png` — « Matrice creuse contre matrice pleine : temps CPU (64 × 64) ».*

**Conditions aux bords** — bords de Dirichlet : PSNR **[ ] dB** ; bords réfléchis : **[ ] dB** ; les bords noirs assombrissent les pixels du bord.
*Figure `fig8_bords.png` — « Conditions aux bords : Dirichlet (bords assombris) contre bords réfléchis ».*

## 6. Ce que le projet montre, et ses limites

- Un problème d'image se ramène à un **système linéaire creux** ; la structure (creuse, symétrique définie positive) permet de choisir un solveur adapté.
- **Moins d'itérations ne signifie pas moins de temps** : le préconditionnement réduit les itérations mais alourdit chacune.
- **Le choix de λ est un compromis** ; il n'existe pas de valeur universelle.
- **Limite** : le lissage de Tikhonov adoucit aussi les contours, car il lisse tout, bruit comme détails. Les méthodes modernes (filtres non locaux, réseaux de neurones) préservent mieux les contours.
- C'est une application **classique** d'analyse numérique : le projet est une mise en œuvre et une étude comparative, pas une nouveauté.

## 7. Question ouverte

> **Notre matrice A = I + λL ne dépend ni du contenu de l'image, ni de son bruit : seulement de sa taille et de λ. Comment un opérateur
> « aveugle » au contenu parvient-il à réduire le bruit — et, avec une autre matrice, le flou — de n'importe quelle image ? Et qu'est-ce qui l'empêche d'être parfait ?**

Pour avancer : que fait une ligne de A à un pixel isolé dans une zone uniforme ? à un pixel situé sur un contour ?
Que devient le système quand le dégradé n'est plus un bruit mais un flou, représenté par une matrice `H` (`(HᵀH + λL)u = Hᵀg`),
et pourquoi son conditionnement est-il alors bien plus grand ? Ces questions sont l'objet de la suite du projet (défloutage et préconditionnement).
   
[← Retour à l'accueil](index.html)
