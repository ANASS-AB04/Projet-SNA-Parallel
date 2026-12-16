/*
 * parametres.c — Lecture et contrôle des paramètres. Spécifications : parametres.h.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "parametres.h"

void parametres_defaut(Params *p)
{
}

int parametres_lire(const char *fichier, int nb_surcharges, char **surcharges, Params *p)
{
    return 0;
}

int parametres_verifier(const Params *p, int nb_procs)
{
    return 0;
}

void parametres_afficher(const Params *p)
{
}
