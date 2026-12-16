/*
    Code séquentiel pour la résolution de l'équation de diffusion 2D par Euler implicite.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <errno.h>
#include <sys/stat.h>

/* Dossier des résultats : projet_parrallel/resultats/ (à côté de code/). Le Makefile le passe en
   chemin absolu (-DDOSSIER_RESULTATS=...), pour que ./sequentiel écrive au même endroit quel que
   soit le dossier courant. Sans le Makefile, chemin relatif à code/. */
#ifndef DOSSIER_RESULTATS
#define DOSSIER_RESULTATS "../resultats"
#endif

typedef struct {
    int    cas;
    int    Nx, Ny;          /* inconnues intérieures                 */
    double Lx, Ly, D;
    double dx, dy, dt;
    double cx, cy, diag;    /* D dt / dx², D dt / dy², 1 + 2cx + 2cy */
} Probleme;


/* ------------------------------------------------------------------------------------------ */
/*  Données des cas tests                                                                     */
/* ------------------------------------------------------------------------------------------ */

double terme_source(const Probleme *pb, double x, double y, double t)
{
    switch (pb->cas){
    case 1:  return 2.0*(x-x*x+y-y*y);
    case 2:  return sin(x)+cos(y);
    default: return exp(-(x-pb->Lx/2.0)*(x-pb->Lx/2.0))*exp(-(y-pb->Ly/2.0)*(y-pb->Ly/2.0))
                    *cos(M_PI*t/2.0);
    }
}

/* Condition sur Γ0 (bords bas et haut) */
double bord_g(const Probleme *pb, double x, double y, double t)
{
    switch (pb->cas){
    case 1:  return 0.0;
    case 2:  return sin(x)+cos(y);
    default: return 0.0;
    }
}

/* Condition sur Γ1 (bords gauche et droit) */
double bord_h(const Probleme *pb, double x, double y, double t)
{
    switch (pb->cas){
    case 1:  return 0.0;
    case 2:  return sin(x)+cos(y);
    default: return 1.0;
    }
}

/* Solution exacte stationnaire (cas 1 et 2, D = 1) ; NAN pour le cas 3 */
double solution_exacte(const Probleme *pb, double x, double y)
{
    switch (pb->cas){
    case 1:  return x*(1.0-x)*y*(1.0-y);
    case 2:  return sin(x)+cos(y);
    default: return NAN;
    }
}


/* ------------------------------------------------------------------------------------------ */
/*  Opérateur et second membre (inconnue (i, j), i = 1..Nx, j = 1..Ny : k = (j-1) Nx + (i-1)) */
/* ------------------------------------------------------------------------------------------ */

/* y = A x, sans stocker A. Un voisin sur le bord ne contribue pas (il est au second membre). */
void appliquer_A(const Probleme *pb, const double *x, double *y)
{
    int nx=pb->Nx, ny=pb->Ny;
    for (int j=0; j<ny; j++){
        for (int i=0; i<nx; i++){
            int k=j*nx+i;
            double s=pb->diag*x[k];
            if (i>0)    s-=pb->cx*x[k-1];     // voisin gauche
            if (i<nx-1) s-=pb->cx*x[k+1];     // voisin droit
            if (j>0)    s-=pb->cy*x[k-nx];    // voisin bas
            if (j<ny-1) s-=pb->cy*x[k+nx];    // voisin haut
            y[k]=s;
        }
    }
}

/* b = u^n + dt f(t) + contributions des bords (g en bas et en haut, h à gauche et à droite) */
void second_membre(const Probleme *pb, const double *u_n, double t, double *b)
{
    int nx=pb->Nx, ny=pb->Ny;
    for (int j=1; j<=ny; j++){
        double y=j*pb->dy;
        for (int i=1; i<=nx; i++){
            double x=i*pb->dx;
            int k=(j-1)*nx+(i-1);
            b[k]=u_n[k]+pb->dt*terme_source(pb, x, y, t);
            if (i==1)  b[k]+=pb->cx*bord_h(pb, 0.0,    y, t);
            if (i==nx) b[k]+=pb->cx*bord_h(pb, pb->Lx, y, t);
            if (j==1)  b[k]+=pb->cy*bord_g(pb, x, 0.0,    t);
            if (j==ny) b[k]+=pb->cy*bord_g(pb, x, pb->Ly, t);
        }
    }
}


/* ------------------------------------------------------------------------------------------ */
/*  Gradient conjugué                                                                         */
/* ------------------------------------------------------------------------------------------ */

double prod_scal(int n, const double *a, const double *b)
{
    double s=0.0;
    for (int k=0; k<n; k++) s+=a[k]*b[k];
    return s;
}

/*
 * Résout A x = b. x : initialisation en entrée, solution en sortie.
 * r, p, q : tableaux de travail de taille n (alloués une fois pour toute la boucle en temps).
 * Arrêt si ||b − A x|| <= tol ||b||. Retour : nombre d'itérations, ou -1 sans convergence.
 */
int gradient_conjugue(const Probleme *pb, const double *b, double *x, double tol, int itmax,
                      double *r, double *p, double *q)
{
    int n=pb->Nx*pb->Ny;

    double norm_b=sqrt(prod_scal(n, b, b));
    if (norm_b==0.0){
        for (int k=0; k<n; k++) x[k]=0.0;
        return 0;
    }

    // r = b − A x ;  p = r
    appliquer_A(pb, x, q);
    for (int k=0; k<n; k++){
        r[k]=b[k]-q[k];
        p[k]=r[k];
    }
    double rr=prod_scal(n, r, r);

    int it=0;
    while (sqrt(rr)>tol*norm_b && it<itmax){
        appliquer_A(pb, p, q);                    // q = A p
        double alpha=rr/prod_scal(n, p, q);
        for (int k=0; k<n; k++){
            x[k]+=alpha*p[k];
            r[k]-=alpha*q[k];
        }
        double rr_new=prod_scal(n, r, r);
        double beta=rr_new/rr;
        rr=rr_new;
        for (int k=0; k<n; k++) p[k]=r[k]+beta*p[k];
        it++;
    }

    if (sqrt(rr)>tol*norm_b){
        fprintf(stderr, "GC : pas de convergence après %d itérations (||r||/||b|| = %e)\n",
                it, sqrt(rr)/norm_b);
        return -1;
    }
    return it;
}


/* ------------------------------------------------------------------------------------------ */
/*  Sorties                                                                                   */
/* ------------------------------------------------------------------------------------------ */

int creer_dossier(const char *chemin)
{
    if (mkdir(chemin, 0755)!=0 && errno!=EEXIST){
        perror(chemin);
        return -1;
    }
    return 0;
}

/* Écrit « x y u u_exacte » sur toute la grille, bords compris (une ligne vide entre deux
   lignes y = cste, pour gnuplot pm3d). Les coins prennent la valeur de h (Γ1). */
void ecrire_solution(const Probleme *pb, const double *u, double t, const char *fichier)
{
    FILE *fp=fopen(fichier, "w");
    if (fp==NULL){
        perror(fichier);
        return;
    }
    int nx=pb->Nx, ny=pb->Ny;
    for (int j=0; j<=ny+1; j++){
        double y=j*pb->dy;
        for (int i=0; i<=nx+1; i++){
            double x=i*pb->dx, val;
            if (i==0 || i==nx+1)      val=bord_h(pb, x, y, t);
            else if (j==0 || j==ny+1) val=bord_g(pb, x, y, t);
            else                      val=u[(j-1)*nx+(i-1)];
            fprintf(fp, "%.10e %.10e %.15e %.15e\n", x, y, val, solution_exacte(pb, x, y));
        }
        fprintf(fp, "\n");
    }
    fclose(fp);
}

double chrono(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec+1e-9*ts.tv_nsec;
}


/* ------------------------------------------------------------------------------------------ */

int main(int argc, char **argv)
{
    if (argc<2){
        fprintf(stderr, "Usage : %s <cas : 1, 2 ou 3> [N] [dt] [Tf]\n", argv[0]);
        return 1;
    }

    // Paramètres
    Probleme pb;
    pb.cas=atoi(argv[1]);
    if (pb.cas<1 || pb.cas>3){
        fprintf(stderr, "cas = %s : doit valoir 1, 2 ou 3\n", argv[1]);
        return 1;
    }
    int stationnaire=(pb.cas!=3);

    int N=(argc>2) ? atoi(argv[2]) : 100;
    pb.Nx=N;
    pb.Ny=N;
    pb.Lx=1.0;
    pb.Ly=1.0;
    pb.D=1.0;
    pb.dt=(argc>3) ? atof(argv[3]) : (stationnaire ? 1.0 : 0.01);
    double Tf=(argc>4) ? atof(argv[4]) : (stationnaire ? 1000.0 : 8.0);
    if (N<1 || pb.dt<=0.0 || Tf<pb.dt){
        fprintf(stderr, "Paramètres invalides : N >= 1, dt > 0, Tf >= dt\n");
        return 1;
    }

    pb.dx=pb.Lx/(pb.Nx+1);
    pb.dy=pb.Ly/(pb.Ny+1);
    pb.cx=pb.D*pb.dt/(pb.dx*pb.dx);
    pb.cy=pb.D*pb.dt/(pb.dy*pb.dy);
    pb.diag=1.0+2.0*pb.cx+2.0*pb.cy;

    double tol=1e-12, tol_stat=1e-10, periode=4.0;
    int itmax=10000;
    int nb_pas=(int)round(Tf/pb.dt);
    int n=pb.Nx*pb.Ny;

    printf("Cas %d : Nx = Ny = %d (%d inconnues), dt = %g, Tf = %g (%d pas max)\n",
           pb.cas, N, n, pb.dt, Tf, nb_pas);

    double *u     =(double *)malloc(n*sizeof(double));
    double *u_old =(double *)malloc(n*sizeof(double));
    double *u_prec=(double *)malloc(n*sizeof(double));   // cas 3 : u(Tf − periode)
    double *b     =(double *)malloc(n*sizeof(double));
    double *r     =(double *)malloc(n*sizeof(double));
    double *p     =(double *)malloc(n*sizeof(double));
    double *q     =(double *)malloc(n*sizeof(double));
    if (!u || !u_old || !u_prec || !b || !r || !p || !q){
        fprintf(stderr, "Allocation impossible\n");
        return 1;
    }

    // Condition initiale u(x, y, 0) = 0
    for (int k=0; k<n; k++) u[k]=0.0;

    int pas_periode=(int)round(periode/pb.dt);
    int pas_prec=nb_pas-pas_periode;                       // pas où l'on garde u(Tf − periode)
    int freq_affichage=(int)round(0.5/pb.dt);
    if (freq_affichage<1) freq_affichage=1;
    int k_centre=((pb.Ny+1)/2-1)*pb.Nx+(pb.Nx+1)/2-1;      // point le plus proche du centre

    int pas_unite=(int)round(1.0/pb.dt);                  // cas 3 : un instantané par unité de temps
    if (pas_unite<1) pas_unite=1;

    if (!stationnaire && pas_prec==0)
        for (int k=0; k<n; k++) u_prec[k]=u[k];

    // Fichiers de sortie : DOSSIER_RESULTATS/sequentiel_cas<cas>/
    //   centre.dat          : « t u(centre) » à chaque pas de temps
    //   instant_t<t>.dat    : cas 3, un instantané par unité de temps sur la dernière période
    //   sol_0.dat           : solution finale
    char dossier[1024], fichier[1100];
    snprintf(dossier, sizeof dossier, "%s/sequentiel_cas%d", DOSSIER_RESULTATS, pb.cas);
    if (creer_dossier(DOSSIER_RESULTATS)!=0 || creer_dossier(dossier)!=0) return 1;
    snprintf(fichier, sizeof fichier, "%s/centre.dat", dossier);
    FILE *fp_centre=fopen(fichier, "w");
    if (fp_centre==NULL){
        perror(fichier);
        return 1;
    }
    fprintf(fp_centre, "# t u(x=%g, y=%g)\n", ((pb.Nx+1)/2)*pb.dx, ((pb.Ny+1)/2)*pb.dy);
    fprintf(fp_centre, "%.6e %.15e\n", 0.0, u[k_centre]);

    // Boucle en temps (Euler implicite)
    double t=0.0, ecart=0.0, t0=chrono();
    long it_total=0;
    int pas, converge=0;
    for (pas=1; pas<=nb_pas; pas++){
        t=pas*pb.dt;

        second_membre(&pb, u, t, b);
        for (int k=0; k<n; k++) u_old[k]=u[k];

        // u^n sert d'initialisation au GC
        int it=gradient_conjugue(&pb, b, u, tol, itmax, r, p, q);
        if (it<0){
            fprintf(stderr, "Arrêt au pas %d (t = %g)\n", pas, t);
            return 1;
        }
        it_total+=it;
        fprintf(fp_centre, "%.6e %.15e\n", t, u[k_centre]);

        if (stationnaire){
            ecart=0.0;
            for (int k=0; k<n; k++)
                if (fabs(u[k]-u_old[k])>ecart) ecart=fabs(u[k]-u_old[k]);
            if (ecart<tol_stat){
                converge=1;
                break;
            }
        } else {
            if (pas%freq_affichage==0)
                printf("t = %6.2f   u(centre) = % .10e   (GC : %d it.)\n", t, u[k_centre], it);
            if (pas==pas_prec)
                for (int k=0; k<n; k++) u_prec[k]=u[k];
            if (pas_prec>=0 && pas>pas_prec && (pas-pas_prec)%pas_unite==0){
                snprintf(fichier, sizeof fichier, "%s/instant_t%.2f.dat", dossier, t);
                ecrire_solution(&pb, u, t, fichier);
            }
        }
    }
    fclose(fp_centre);
    if (pas>nb_pas) pas=nb_pas;
    double temps=chrono()-t0;

    printf("%d pas de temps, %ld itérations de GC (%.1f par pas), temps = %.3f s\n",
           pas, it_total, (double)it_total/pas, temps);

    if (stationnaire){
        if (converge)
            printf("État stationnaire atteint à t = %g (max |u^{n+1} - u^n| = %e)\n", t, ecart);
        else
            printf("ATTENTION : état stationnaire non atteint à Tf = %g (max |u^{n+1} - u^n| = %e)\n",
                   Tf, ecart);

        // Erreur par rapport à la solution exacte
        double einf=0.0, el2=0.0;
        for (int j=1; j<=pb.Ny; j++){
            for (int i=1; i<=pb.Nx; i++){
                double e=fabs(u[(j-1)*pb.Nx+(i-1)]-solution_exacte(&pb, i*pb.dx, j*pb.dy));
                if (e>einf) einf=e;
                el2+=e*e;
            }
        }
        el2=sqrt(el2*pb.dx*pb.dy);
        printf("ERREUR cas=%d Nx=%d Ny=%d np=1 einf=%e el2=%e\n", pb.cas, pb.Nx, pb.Ny, einf, el2);
    } else if (pas_prec>=0){
        // Périodicité : max |u(Tf) − u(Tf − periode)|
        double ecart_periode=0.0;
        for (int k=0; k<n; k++)
            if (fabs(u[k]-u_prec[k])>ecart_periode) ecart_periode=fabs(u[k]-u_prec[k]);
        printf("Périodicité : max |u(%g) - u(%g)| = %e\n", t, t-pas_periode*pb.dt, ecart_periode);
    } else {
        printf("Tf < %g : pas de test de périodicité\n", periode);
    }

    // Solution finale
    snprintf(fichier, sizeof fichier, "%s/sol_0.dat", dossier);
    ecrire_solution(&pb, u, t, fichier);
    printf("Sorties écrites dans %s/\n", dossier);

    free(u); free(u_old); free(u_prec); free(b); free(r); free(p); free(q);
    return 0;
}
