/*
 * sorties.c — Fichiers de résultats, erreurs, bilan de performance. Spécifications : sorties.h.
 */
#include <stdio.h>
#include <string.h>
#include <errno.h>
#include <math.h>
#include <sys/stat.h>
#include <mpi.h>

#include "sorties.h"
#include "probleme.h"

int sorties_preparer(const Params *p, const SousDomaine *sd)
{
    return 0;
}

void sorties_ecrire_solution(const Params *p, const SousDomaine *sd, const double *u, int n)
{
}

void sorties_erreurs(const Params *p, const SousDomaine *sd, const double *u,
                     double *e_inf, double *e_l2)
{
}

void sorties_bilan_perf(const Params *p, const SousDomaine *sd, const Chronos *c)
{
}
