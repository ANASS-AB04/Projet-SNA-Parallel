#!/usr/bin/env python3
"""plot_solutions.py — Tracé des solutions du code séquentiel (./sequentiel 1 | 2 | 3).

Arborescence (chemins par défaut, indépendants du dossier courant) :
    projet_parrallel/code/scripts/plot_solutions.py   ce script
    projet_parrallel/resultats/                       données (écrites par ./sequentiel)
    projet_parrallel/figures/                         figures produites

Fichiers lus dans <resultats>/sequentiel_cas<k>/ :
    sol_0.dat           solution finale, lignes « x y u u_exacte » (bords compris)
    instant_t<t>.dat    cas 3 : instantanés sur la dernière période (même format)
    centre.dat          cas 3 : « t u(centre) » à chaque pas de temps

Figures produites dans <sortie>/ :
    solution_cas1.png, solution_cas2.png   u numérique, u exacte, erreur |u − u_ex|
    solution_cas3_instantanes.png          u sur la dernière période (échelle commune)
    solution_cas3_centre.png               u(centre) en fonction du temps

Usage :
    python3 scripts/plot_solutions.py                       # tous les cas présents
    python3 scripts/plot_solutions.py --cas 2 --format pdf    # un seul cas, en PDF
"""
import argparse
import glob
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# Rampes à une seule teinte, du clair (≈ 0) au foncé : bleu pour u, orange pour l'erreur.
BLEU = LinearSegmentedColormap.from_list(
    "bleu", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])
ORANGE = LinearSegmentedColormap.from_list(
    "orange", ["#fde6d8", "#f9b48d", "#f47230", "#c9541a", "#8f3a10"])
# Dossier projet_parrallel/ (parent de code/scripts/) : chemins par défaut indépendants du
# dossier courant
PROJET = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

TRAIT = "#2370cd"
ENCRE = "#1f1f1f"
ENCRE_SECONDAIRE = "#5c5c5c"

plt.rcParams.update({
    "font.size": 10,
    "text.color": ENCRE,
    "axes.labelcolor": ENCRE,
    "axes.edgecolor": "#9a9a9a",
    "axes.linewidth": 0.8,
    "xtick.color": ENCRE_SECONDAIRE,
    "ytick.color": ENCRE_SECONDAIRE,
    "figure.dpi": 100,
})

DESCRIPTION = {
    1: r"cas 1 : $f = 2(x - x^2 + y - y^2)$, $g = h = 0$",
    2: r"cas 2 : $f = g = h = \sin x + \cos y$",
    3: r"cas 3 : $f = e^{-(x-1/2)^2} e^{-(y-1/2)^2} \cos(\pi t/2)$, $g = 0$, $h = 1$",
}


def lire_grille(fichier):
    """Lit un fichier « x y u u_exacte » écrit ligne y = cste par ligne y = cste.

    Retourne (X, Y, U, U_exacte), tableaux 2D indexés [j, i] (j suit y, i suit x).
    """
    donnees = np.loadtxt(fichier)
    nx = np.unique(donnees[:, 0]).size
    ny = donnees.shape[0] // nx
    X, Y, U, Ue = (donnees[:, c].reshape(ny, nx) for c in range(4))
    return X, Y, U, Ue


def carte(ax, X, Y, Z, cmap, vmin=None, vmax=None, titre="", etiquette=""):
    """Carte de couleur d'un champ 2D, avec sa barre de couleur."""
    im = ax.pcolormesh(X, Y, Z, cmap=cmap, vmin=vmin, vmax=vmax, shading="nearest",
                       rasterized=True)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(titre, fontsize=10)
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.82, pad=0.03)
    cb.set_label(etiquette)
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=ENCRE_SECONDAIRE)
    return im


def tracer_stationnaire(cas, dossier, sortie, fmt):
    """Cas 1 et 2 : solution numérique, solution exacte et erreur ponctuelle."""
    X, Y, U, Ue = lire_grille(os.path.join(dossier, "sol_0.dat"))
    E = np.abs(U - Ue)
    n = X.shape[1] - 2
    vmin, vmax = min(U.min(), Ue.min()), max(U.max(), Ue.max())

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), constrained_layout=True)
    fig.get_layout_engine().set(wspace=0.06)
    carte(axes[0], X, Y, U, BLEU, vmin, vmax, "Solution numérique $u$", "u")
    carte(axes[1], X, Y, Ue, BLEU, vmin, vmax, r"Solution exacte $u_{ex}$", "u")
    carte(axes[2], X, Y, E, ORANGE, 0.0, None,
          rf"Erreur $|u - u_{{ex}}|$ (max = {E.max():.2e})", "erreur")
    fig.suptitle(f"{DESCRIPTION[cas]}  —  $N_x = N_y = {n}$, état stationnaire", fontsize=11)

    chemin = os.path.join(sortie, f"solution_cas{cas}.{fmt}")
    fig.savefig(chemin, dpi=200)
    plt.close(fig)
    return [chemin]


def tracer_periodique(dossier, sortie, fmt):
    """Cas 3 : instantanés de la dernière période et u(centre) en fonction du temps."""
    chemins = []

    # Instantanés, triés par temps, sur une échelle de couleur commune
    instants = []
    for f in glob.glob(os.path.join(dossier, "instant_t*.dat")):
        m = re.search(r"instant_t([0-9.]+)\.dat$", f)
        if m:
            instants.append((float(m.group(1)), f))
    instants.sort()
    if not instants:
        instants = [(None, os.path.join(dossier, "sol_0.dat"))]

    grilles = [(t, lire_grille(f)) for t, f in instants]
    vmin = min(g[2].min() for _, g in grilles)
    vmax = max(g[2].max() for _, g in grilles)
    n = grilles[0][1][0].shape[1] - 2

    ncol = 2 if len(grilles) > 1 else 1
    nlig = (len(grilles) + ncol - 1) // ncol
    fig, axes = plt.subplots(nlig, ncol, figsize=(4.3 * ncol + 1.2, 4.2 * nlig + 0.6),
                             constrained_layout=True, squeeze=False, sharex=True, sharey=True)
    niveaux = np.linspace(0.1, 0.9, 9)                    # isolignes communes aux instantanés
    for ax, (t, (X, Y, U, _)) in zip(axes.flat, grilles):
        im = ax.pcolormesh(X, Y, U, cmap=BLEU, vmin=vmin, vmax=vmax, shading="nearest",
                           rasterized=True)
        cs = ax.contour(X, Y, U, levels=niveaux, colors="white", linewidths=0.7, alpha=0.85)
        ax.clabel(cs, levels=niveaux[::2], fontsize=7, fmt="%.1f")
        ax.set_aspect("equal")
        if t is None:
            ax.set_title("Solution finale", fontsize=10)
        else:
            phase = int(round(np.cos(np.pi * t / 2)))
            ax.set_title(rf"$t = {t:g}$   ($\cos(\pi t/2) = {phase}$)", fontsize=10)
    for ax in axes.flat[len(grilles):]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("x")
    for ax in axes[:, 0]:
        ax.set_ylabel("y")
    cb = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.6, pad=0.02)
    cb.set_label("u")
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=ENCRE_SECONDAIRE)
    fig.suptitle(f"{DESCRIPTION[3]}\n$N_x = N_y = {n}$, dernière période "
                 "(isolignes tous les 0,1)", fontsize=11)
    chemin = os.path.join(sortie, f"solution_cas3_instantanes.{fmt}")
    fig.savefig(chemin, dpi=200)
    plt.close(fig)
    chemins.append(chemin)

    # u(centre) en fonction du temps
    fichier_centre = os.path.join(dossier, "centre.dat")
    if os.path.exists(fichier_centre):
        with open(fichier_centre) as fp:
            entete = fp.readline()
        m = re.search(r"x=([0-9.eE+-]+), y=([0-9.eE+-]+)", entete)
        point = f"({float(m.group(1)):.3f}, {float(m.group(2)):.3f})" if m else "centre"
        t, uc = np.loadtxt(fichier_centre, unpack=True)

        fig, ax = plt.subplots(figsize=(8, 3.6), constrained_layout=True)
        ax.plot(t, uc, color=TRAIT, lw=2)
        for tk in range(4, int(t[-1]) + 1, 4):        # débuts de période
            ax.axvline(tk, color="#d0d0d0", lw=0.8, zorder=0)
        if instants[0][0] is not None:
            ti = np.array([ti for ti, _ in instants])
            ui = np.interp(ti, t, uc)
            ax.plot(ti, ui, "o", ms=6, color=TRAIT, mec="white", mew=1.5, zorder=3)
        ax.set_xlabel("t")
        ax.set_ylabel(f"u{point}")
        ax.set_title("Évolution au centre du domaine : régime périodique de période 4 "
                     "(points : instantanés tracés)", fontsize=10)
        ax.grid(axis="y", color="#ececec", lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(t[0], t[-1])
        chemin = os.path.join(sortie, f"solution_cas3_centre.{fmt}")
        fig.savefig(chemin, dpi=200)
        plt.close(fig)
        chemins.append(chemin)

    return chemins


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cas", type=int, nargs="*", default=[1, 2, 3],
                        help="cas à tracer (défaut : 1 2 3, ceux qui ont été calculés)")
    parser.add_argument("--resultats", default=os.path.join(PROJET, "resultats"),
                        help="dossier des résultats (défaut : projet_parrallel/resultats)")
    parser.add_argument("--sortie", default=os.path.join(PROJET, "figures"),
                        help="dossier des figures (défaut : projet_parrallel/figures)")
    parser.add_argument("--format", default="png", choices=["png", "pdf", "svg"])
    args = parser.parse_args()

    os.makedirs(args.sortie, exist_ok=True)
    produits = []
    for cas in args.cas:
        dossier = os.path.join(args.resultats, f"sequentiel_cas{cas}")
        if not os.path.exists(os.path.join(dossier, "sol_0.dat")):
            print(f"cas {cas} : {dossier}/sol_0.dat absent, lancer d'abord ./sequentiel {cas}",
                  file=sys.stderr)
            continue
        if cas in (1, 2):
            produits += tracer_stationnaire(cas, dossier, args.sortie, args.format)
        else:
            produits += tracer_periodique(dossier, args.sortie, args.format)

    for chemin in produits:
        print(f"Figure écrite : {chemin}")
    return 0 if produits else 1


if __name__ == "__main__":
    sys.exit(main())
