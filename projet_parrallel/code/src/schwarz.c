/*
 * schwarz.c — Échanges d'interface et critère d'arrêt global. Spécifications : schwarz.h.
 *
 * Deux sens d'échange, chacun avec son étiquette :
 *   TAG_BAS  : message envoyé au voisin du BAS  (reçu par lui dans bord_haut) ;
 *   TAG_HAUT : message envoyé au voisin du HAUT (reçu par lui dans bord_bas).
 * Les voisins absents valent MPI_PROC_NULL : envois et réceptions sans effet, et le tampon de
 * réception (qui contient alors g) n'est pas modifié.
 */
#include <stdlib.h>
#include <math.h>
#include <mpi.h>

#include "schwarz.h"

#define TAG_BAS  1
#define TAG_HAUT 2

int schwarz_allouer(TamponsSchwarz *t, const SousDomaine *sd)
{
    t->envoi_bas  = malloc(sd->nx * sizeof(double));
    t->envoi_haut = malloc(sd->nx * sizeof(double));
    return (t->envoi_bas == NULL || t->envoi_haut == NULL);
}

void schwarz_liberer(TamponsSchwarz *t)
{
    free(t->envoi_bas);
    free(t->envoi_haut);
    t->envoi_bas = t->envoi_haut = NULL;
}

/*
 * Robin : remplit les tampons avec (2 dy / alpha) R, R = alpha du/dn + beta u calculé sur
 * l'itéré local, à la ligne où le voisin impose sa condition (voir schwarz.h) :
 *   vers le bas  (ligne r-1, normale +y du voisin)       : (u[r] - u[r-2])     + c u[r-1]
 *   vers le haut (ligne m = ny_loc-r, normale -y du voisin) : (u[m-1] - u[m+1]) + c u[m]
 * avec c = 2 dy beta / alpha. Il faut r >= 2.
 */
static void preparer_robin(const Params *p, const SousDomaine *sd, const double *u,
                           TamponsSchwarz *t)
{
    const int nx = sd->nx, r = p->recouvrement;
    const double c = 2.0 * sd->dy * p->beta / p->alpha;

    if (sd->voisin_bas != MPI_PROC_NULL) {
        const double *l_m = &u[(r - 2) * nx], *l_0 = &u[(r - 1) * nx], *l_p = &u[r * nx];
        for (int i = 0; i < nx; i++)
            t->envoi_bas[i] = (l_p[i] - l_m[i]) + c * l_0[i];
    }
    if (sd->voisin_haut != MPI_PROC_NULL) {
        const int m = sd->ny_loc - r;
        const double *l_m = &u[(m - 1) * nx], *l_0 = &u[m * nx], *l_p = &u[(m + 1) * nx];
        for (int i = 0; i < nx; i++)
            t->envoi_haut[i] = (l_m[i] - l_p[i]) + c * l_0[i];
    }
}

/* Variante bloquante : deux MPI_Sendrecv successifs (vers le bas, puis vers le haut). */
static void echanger_bloquant(const SousDomaine *sd,
                              const double *envoi_bas, const double *envoi_haut,
                              double *bord_bas, double *bord_haut)
{
    const int nx = sd->nx;

    /* phase 1 : chacun envoie en bas et reçoit d'en haut */
    MPI_Sendrecv(envoi_bas, nx, MPI_DOUBLE, sd->voisin_bas,  TAG_BAS,
                 bord_haut, nx, MPI_DOUBLE, sd->voisin_haut, TAG_BAS,
                 sd->comm, MPI_STATUS_IGNORE);
    /* phase 2 : chacun envoie en haut et reçoit d'en bas */
    MPI_Sendrecv(envoi_haut, nx, MPI_DOUBLE, sd->voisin_haut, TAG_HAUT,
                 bord_bas,   nx, MPI_DOUBLE, sd->voisin_bas,  TAG_HAUT,
                 sd->comm, MPI_STATUS_IGNORE);
}

/* Variante non bloquante : réceptions postées d'abord, puis envois, puis attente des quatre. */
static void echanger_non_bloquant(const SousDomaine *sd,
                                  const double *envoi_bas, const double *envoi_haut,
                                  double *bord_bas, double *bord_haut)
{
    const int nx = sd->nx;
    MPI_Request req[4];

    MPI_Irecv(bord_haut,  nx, MPI_DOUBLE, sd->voisin_haut, TAG_BAS,  sd->comm, &req[0]);
    MPI_Irecv(bord_bas,   nx, MPI_DOUBLE, sd->voisin_bas,  TAG_HAUT, sd->comm, &req[1]);
    MPI_Isend(envoi_bas,  nx, MPI_DOUBLE, sd->voisin_bas,  TAG_BAS,  sd->comm, &req[2]);
    MPI_Isend(envoi_haut, nx, MPI_DOUBLE, sd->voisin_haut, TAG_HAUT, sd->comm, &req[3]);
    /* ni u (ou les tampons d'envoi) ni bord_* ne doivent être touchés avant cette attente */
    MPI_Waitall(4, req, MPI_STATUSES_IGNORE);
}

void schwarz_echanger(const Params *p, const SousDomaine *sd, const double *u,
                      TamponsSchwarz *t, double *bord_bas, double *bord_haut, Chronos *c)
{
    const double t0 = MPI_Wtime();
    const int nx = sd->nx, r = p->recouvrement;
    const double *envoi_bas, *envoi_haut;

    if (p->alpha == 0.0) {
        /* Dirichlet : les lignes envoyées sont contiguës dans u, aucune copie */
        envoi_bas  = &u[r * nx];
        envoi_haut = &u[(sd->ny_loc - 1 - r) * nx];
    } else {
        preparer_robin(p, sd, u, t);
        envoi_bas  = t->envoi_bas;
        envoi_haut = t->envoi_haut;
    }

    if (p->comm_non_bloquante)
        echanger_non_bloquant(sd, envoi_bas, envoi_haut, bord_bas, bord_haut);
    else
        echanger_bloquant(sd, envoi_bas, envoi_haut, bord_bas, bord_haut);

    c->comm += MPI_Wtime() - t0;
}

double ecart_max_global(const SousDomaine *sd, const double *a, const double *b, Chronos *c)
{
    double local = 0.0, global;
    for (int k = 0; k < sd->n_loc; k++) {
        double e = fabs(a[k] - b[k]);
        if (e > local) local = e;
    }

    const double t0 = MPI_Wtime();
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_MAX, sd->comm);
    c->reduction += MPI_Wtime() - t0;
    return global;
}
