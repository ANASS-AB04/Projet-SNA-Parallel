/*
 * decomposition.c — Découpage en bandes et topologie MPI. Spécifications : decomposition.h.
 */
#include <stdio.h>
#include <mpi.h>

#include "decomposition.h"

void charge(int me, int n, int np, int *debut, int *fin)
{
}

int decomposition_construire(const Params *p, MPI_Comm comm_monde, SousDomaine *sd)
{
    return 0;
}

int indice_local(const SousDomaine *sd, int i, int j)
{
    return 0;
}

void decomposition_afficher(const SousDomaine *sd)
{
}

void decomposition_liberer(SousDomaine *sd)
{
}
