/*
 * solveurs.c — GC et BiCGStab locaux, sans communication. Spécifications : solveurs.h.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "solveurs.h"

int travail_allouer(Travail *w, int n)
{
    return 0;
}

void travail_liberer(Travail *w)
{
}

double produit_scalaire(const double *a, const double *b, int n)
{
    return 0.0;
}

int gradient_conjugue(const Operateur *op, const double *b, double *x,
                      double tol, int itmax, Travail *w)
{
    return 0;
}

int bicgstab(const Operateur *op, const double *b, double *x,
             double tol, int itmax, Travail *w)
{
    return 0;
}

int solveur_resoudre(const Params *p, const Operateur *op, const double *b, double *x, Travail *w)
{
    return 0;
}
