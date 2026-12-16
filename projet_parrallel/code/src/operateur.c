/*
 * operateur.c — Produit matrice-vecteur sans matrice et second membre. Spécifications : operateur.h.
 */
#include "operateur.h"
#include "probleme.h"

void operateur_init(Operateur *op, const Params *p, const SousDomaine *sd)
{
}

void operateur_appliquer(const Operateur *op, const double *x, double *y)
{
}

void operateur_second_membre(const Operateur *op, const Params *p, const SousDomaine *sd,
                             const double *u_n, double t,
                             const double *bord_bas, const double *bord_haut, double *b)
{
}
