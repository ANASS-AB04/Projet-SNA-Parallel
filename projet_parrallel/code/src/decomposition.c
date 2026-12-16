/*
 * decomposition.c — Découpage en bandes et topologie MPI. Spécifications : decomposition.h.
 */
#include <stdio.h>
#include <mpi.h>

#include "decomposition.h"

void charge(int me, int n, int np, int *debut, int *fin)
{
    int q = n / np;          /* lignes par processus           */
    int s = n % np;          /* les s premiers en ont une de plus */

    *debut = me * q + (me < s ? me : s) + 1;
    *fin   = *debut + q - 1 + (me < s ? 1 : 0);
}

int decomposition_construire(const Params *p, MPI_Comm comm_monde, SousDomaine *sd)
{
    int nb_procs, rang_monde;
    MPI_Comm_size(comm_monde, &nb_procs);
    MPI_Comm_rank(comm_monde, &rang_monde);

    /* Contrôles, identiques sur tous les rangs : le plus petit sous-domaine a q lignes propres. */
    int q = p->Ny / nb_procs;
    int r = p->recouvrement;
    if (q < 3) {
        if (rang_monde == 0)
            fprintf(stderr, "decomposition : Ny = %d trop petit pour %d bandes d'au moins 3 lignes\n",
                    p->Ny, nb_procs);
        return 1;
    }
    if (r < 0 || (nb_procs > 1 && r >= q)) {
        if (rang_monde == 0)
            fprintf(stderr, "decomposition : recouvrement r = %d invalide (il faut 0 <= r < %d)\n",
                    r, q);
        return 1;
    }

    /* Topologie cartésienne 1D non périodique : voisins bas (rang - 1) et haut (rang + 1). */
    int dims[1]     = {nb_procs};
    int periodes[1] = {0};
    MPI_Cart_create(comm_monde, 1, dims, periodes, 0, &sd->comm);
    MPI_Comm_rank(sd->comm, &sd->rang);
    sd->nb_procs = nb_procs;
    MPI_Cart_shift(sd->comm, 0, 1, &sd->voisin_bas, &sd->voisin_haut);

    /* Lignes propres, puis extension pour le recouvrement (seulement du côté d'un voisin). */
    charge(sd->rang, p->Ny, nb_procs, &sd->j_debut_propre, &sd->j_fin_propre);
    sd->j_debut = sd->j_debut_propre - (sd->voisin_bas  != MPI_PROC_NULL ? r / 2 : 0);
    sd->j_fin   = sd->j_fin_propre   + (sd->voisin_haut != MPI_PROC_NULL ? (r + 1) / 2 : 0);

    sd->nx     = p->Nx;
    sd->ny_loc = sd->j_fin - sd->j_debut + 1;
    sd->n_loc  = sd->nx * sd->ny_loc;
    sd->dx     = p->Lx / (p->Nx + 1);
    sd->dy     = p->Ly / (p->Ny + 1);
    return 0;
}

int indice_local(const SousDomaine *sd, int i, int j)
{
    return (j - sd->j_debut) * sd->nx + (i - 1);
}

void decomposition_afficher(const SousDomaine *sd)
{
    /* -1 pour « pas de voisin » (MPI_PROC_NULL a une valeur propre à l'implémentation) */
    int bas  = sd->voisin_bas  == MPI_PROC_NULL ? -1 : sd->voisin_bas;
    int haut = sd->voisin_haut == MPI_PROC_NULL ? -1 : sd->voisin_haut;

    for (int k = 0; k < sd->nb_procs; k++) {
        if (k == sd->rang) {
            printf("rang %d : voisins bas %2d haut %2d | lignes [%d,%d] propres [%d,%d] ny_loc %d\n",
                   sd->rang, bas, haut, sd->j_debut, sd->j_fin,
                   sd->j_debut_propre, sd->j_fin_propre, sd->ny_loc);
            fflush(stdout);
        }
        MPI_Barrier(sd->comm);
    }
}

void decomposition_liberer(SousDomaine *sd)
{
    MPI_Comm_free(&sd->comm);
}
