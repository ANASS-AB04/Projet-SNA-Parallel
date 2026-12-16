/*
 * main.c — Équation de la chaleur 2D instationnaire, décomposition de domaine de Schwarz
 *          additif (C + MPI).
 *
 * Usage : mpirun -np <Np> ./chaleur params.dat [cle=valeur ...]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>

#include "chrono.h"
#include "parametres.h"
#include "decomposition.h"
#include "probleme.h"
#include "operateur.h"
#include "solveurs.h"
#include "schwarz.h"
#include "sorties.h"

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);


    MPI_Finalize();
    return 0;
}
