/*
 * schwarz.c — Échanges d'interface et critère d'arrêt global. Spécifications : schwarz.h.
 */
#include <stdlib.h>
#include <math.h>
#include <mpi.h>

#include "schwarz.h"

int schwarz_allouer(TamponsSchwarz *t, const SousDomaine *sd)
{
    return 0;
}

void schwarz_liberer(TamponsSchwarz *t)
{
}

void schwarz_echanger(const Params *p, const SousDomaine *sd, const double *u,
                      TamponsSchwarz *t, double *bord_bas, double *bord_haut, Chronos *c)
{
}

double ecart_max_global(const SousDomaine *sd, const double *a, const double *b, Chronos *c)
{
    return 0.0;
}
