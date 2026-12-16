/*
 * test_echanges.c — Test des communications (decomposition.c + schwarz.c), sans le reste du code.
 *
 * Compilation : make test_echanges        Lancement : mpirun -np <N> ./test_echanges
 *
 * Pour r = 0..4 et pour les deux variantes (bloquante, non bloquante) :
 *   - décomposition : lignes propres contiguës et équilibrées, exactement r lignes communes ;
 *   - Dirichlet : avec u(i,j) = 1000 j + i, chaque ligne fantôme doit recevoir la valeur de la
 *     ligne globale j_debut - 1 (resp. j_fin + 1) ; un côté physique garde sa sentinelle ;
 *   - Robin (r >= 2) : avec u = y, la différence centrée est exacte, donc le tampon reçu vaut
 *     (2 dy / alpha)(+alpha + beta y_J) en haut et (2 dy / alpha)(-alpha + beta y_J) en bas ;
 *   - ecart_max_global : le rang p a un écart local p + 1, le maximum global vaut np.
 * Si np = 3, vérifie aussi l'exemple du rapport (Ny = 10, r = 2 : [1,5], [4,8], [7,10]).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "parametres.h"
#include "decomposition.h"
#include "schwarz.h"
#include "chrono.h"

#define SENTINELLE (-12345.0)
#define TOL 1e-12

static int nb_echecs = 0;

static void echec(const SousDomaine *sd, const char *quoi, int r, int nb, double obtenu, double attendu)
{
    if (nb_echecs < 10)
        fprintf(stderr, "ECHEC rang %d : %s (r = %d, non bloquant = %d) obtenu %.15g attendu %.15g\n",
                sd->rang, quoi, r, nb, obtenu, attendu);
    nb_echecs++;
}

static void params_test(Params *p, int Nx, int Ny, int r, double alpha, double beta, int nb)
{
    memset(p, 0, sizeof *p);
    p->Nx = Nx;  p->Ny = Ny;  p->Lx = 1.0;  p->Ly = 1.0;  p->D = 1.0;
    p->recouvrement = r;  p->alpha = alpha;  p->beta = beta;  p->comm_non_bloquante = nb;
}

/* Lignes propres contiguës couvrant 1..Ny, écart de charge <= 1, r lignes communes entre voisins. */
static void verifier_decomposition(const SousDomaine *sd, int Ny, int r)
{
    int loc[4] = {sd->j_debut, sd->j_fin, sd->j_debut_propre, sd->j_fin_propre};
    int *tous = malloc(4 * sd->nb_procs * sizeof(int));
    MPI_Allgather(loc, 4, MPI_INT, tous, 4, MPI_INT, sd->comm);

    if (sd->rang == 0) {
        int min = Ny, max = 0;
        for (int p = 0; p < sd->nb_procs; p++) {
            int *d = &tous[4 * p];
            int n = d[3] - d[2] + 1;
            if (n < min) min = n;
            if (n > max) max = n;
            if (p == 0 && d[2] != 1)                       echec(sd, "premiere ligne propre", r, 0, d[2], 1);
            if (p == sd->nb_procs - 1 && d[3] != Ny)       echec(sd, "derniere ligne propre", r, 0, d[3], Ny);
            if (p > 0 && d[2] != tous[4 * (p - 1) + 3] + 1) echec(sd, "lignes propres contigues", r, 0, d[2], tous[4 * (p - 1) + 3] + 1);
            if (p > 0) {
                int communes = tous[4 * (p - 1) + 1] - d[0] + 1;
                if (communes != r) echec(sd, "lignes communes", r, 0, communes, r);
            }
        }
        if (max - min > 1) echec(sd, "equilibrage", r, 0, max - min, 1);
    }
    free(tous);
}

static void tester_dirichlet(const SousDomaine *sd, const Params *p, TamponsSchwarz *t, double *u,
                             double *bas, double *haut, Chronos *c)
{
    const int nx = sd->nx, r = p->recouvrement, nb = p->comm_non_bloquante;

    for (int j = sd->j_debut; j <= sd->j_fin; j++)
        for (int i = 1; i <= nx; i++)
            u[indice_local(sd, i, j)] = 1000.0 * j + i;
    for (int i = 0; i < nx; i++) bas[i] = haut[i] = SENTINELLE;

    schwarz_echanger(p, sd, u, t, bas, haut, c);

    for (int i = 1; i <= nx; i++) {
        double att_bas  = sd->voisin_bas  == MPI_PROC_NULL ? SENTINELLE : 1000.0 * (sd->j_debut - 1) + i;
        double att_haut = sd->voisin_haut == MPI_PROC_NULL ? SENTINELLE : 1000.0 * (sd->j_fin + 1) + i;
        if (bas[i - 1]  != att_bas)  echec(sd, "Dirichlet bord_bas",  r, nb, bas[i - 1],  att_bas);
        if (haut[i - 1] != att_haut) echec(sd, "Dirichlet bord_haut", r, nb, haut[i - 1], att_haut);
    }
}

static void tester_robin(const SousDomaine *sd, const Params *p, TamponsSchwarz *t, double *u,
                         double *bas, double *haut, Chronos *c)
{
    const int nx = sd->nx, r = p->recouvrement, nb = p->comm_non_bloquante;
    const double dy = sd->dy, a = p->alpha, b = p->beta;

    for (int j = sd->j_debut; j <= sd->j_fin; j++)
        for (int i = 1; i <= nx; i++)
            u[indice_local(sd, i, j)] = j * dy;
    for (int i = 0; i < nx; i++) bas[i] = haut[i] = SENTINELLE;

    schwarz_echanger(p, sd, u, t, bas, haut, c);

    /* bas : condition sur la ligne j_debut (normale -y) ; haut : sur la ligne j_fin (normale +y) */
    double att_bas  = sd->voisin_bas  == MPI_PROC_NULL ? SENTINELLE
                    : 2.0 * dy / a * (-a + b * sd->j_debut * dy);
    double att_haut = sd->voisin_haut == MPI_PROC_NULL ? SENTINELLE
                    : 2.0 * dy / a * ( a + b * sd->j_fin * dy);
    for (int i = 0; i < nx; i++) {
        if (fabs(bas[i]  - att_bas)  > TOL) echec(sd, "Robin bord_bas",  r, nb, bas[i],  att_bas);
        if (fabs(haut[i] - att_haut) > TOL) echec(sd, "Robin bord_haut", r, nb, haut[i], att_haut);
    }
}

static void tester_ecart(const SousDomaine *sd, Chronos *c)
{
    double *a = calloc(sd->n_loc, sizeof(double));
    double *b = calloc(sd->n_loc, sizeof(double));
    a[sd->n_loc / 2] = sd->rang + 1.0;
    double e = ecart_max_global(sd, a, b, c);
    if (e != sd->nb_procs) echec(sd, "ecart_max_global", 0, 0, e, sd->nb_procs);
    free(a);
    free(b);
}

/* Construit la décomposition pour (Ny, r) et lance tous les tests d'échange. */
static void tester_configuration(int Nx, int Ny, int r)
{
    Params p;
    SousDomaine sd;
    TamponsSchwarz t;
    Chronos c = {0};

    params_test(&p, Nx, Ny, r, 0.0, 1.0, 0);
    if (decomposition_construire(&p, MPI_COMM_WORLD, &sd) != 0) {
        nb_echecs++;
        return;
    }
    verifier_decomposition(&sd, Ny, r);

    double *u    = malloc(sd.n_loc * sizeof(double));
    double *bas  = malloc(sd.nx * sizeof(double));
    double *haut = malloc(sd.nx * sizeof(double));
    schwarz_allouer(&t, &sd);

    for (int nb = 0; nb <= 1; nb++) {
        params_test(&p, Nx, Ny, r, 0.0, 1.0, nb);
        tester_dirichlet(&sd, &p, &t, u, bas, haut, &c);
        if (r >= 2) {
            params_test(&p, Nx, Ny, r, 0.5, 3.0, nb);
            tester_robin(&sd, &p, &t, u, bas, haut, &c);
        }
    }
    tester_ecart(&sd, &c);

    schwarz_liberer(&t);
    free(u);
    free(bas);
    free(haut);
    decomposition_liberer(&sd);
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rang, np;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang);
    MPI_Comm_size(MPI_COMM_WORLD, &np);

    const int Nx = 5, Ny = 4 * np + 6;
    for (int r = 0; r <= 4; r++)
        tester_configuration(Nx, Ny, r);

    /* Exemple de la figure 1 du rapport */
    if (np == 3) {
        Params p;
        SousDomaine sd;
        params_test(&p, 6, 10, 2, 0.0, 1.0, 0);
        if (decomposition_construire(&p, MPI_COMM_WORLD, &sd) == 0) {
            const int att[3][2] = {{1, 5}, {4, 8}, {7, 10}};
            if (rang == 0) printf("Exemple du rapport (Ny = 10, np = 3, r = 2) :\n");
            fflush(stdout);
            MPI_Barrier(sd.comm);
            decomposition_afficher(&sd);
            if (sd.j_debut != att[sd.rang][0]) echec(&sd, "exemple j_debut", 2, 0, sd.j_debut, att[sd.rang][0]);
            if (sd.j_fin   != att[sd.rang][1]) echec(&sd, "exemple j_fin",   2, 0, sd.j_fin,   att[sd.rang][1]);
            decomposition_liberer(&sd);
        } else {
            nb_echecs++;
        }
    }

    int total;
    MPI_Allreduce(&nb_echecs, &total, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rang == 0) {
        if (total == 0) printf("test_echanges : OK (np = %d, Ny = %d, r = 0..4, bloquant et non bloquant)\n", np, Ny);
        else            printf("test_echanges : %d ECHEC(S) (np = %d)\n", total, np);
    }
    MPI_Finalize();
    return total != 0;
}
