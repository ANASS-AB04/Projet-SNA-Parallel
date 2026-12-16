/*
 * probleme.c — Termes source, conditions aux limites, solutions exactes. Spécifications : probleme.h.
 */
#include <math.h>

#include "probleme.h"

double probleme_f(const Params *p, double x, double y, double t)
{
    return 0.0;
}

double probleme_g(const Params *p, double x, double y, double t)
{
    return 0.0;
}

double probleme_h(const Params *p, double x, double y, double t)
{
    return 0.0;
}

double probleme_u_exacte(const Params *p, double x, double y)
{
    return 0.0;
}

int probleme_est_stationnaire(const Params *p)
{
    return 0;
}

void probleme_condition_initiale(const Params *p, const SousDomaine *sd, double *u)
{
}

void probleme_bords_physiques(const Params *p, const SousDomaine *sd, double t,
                              double *bord_bas, double *bord_haut)
{
}
