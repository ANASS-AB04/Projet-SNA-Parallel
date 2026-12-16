# =============================================================================
#  Makefile — Chaleur 2D, décomposition de domaine de Schwarz additif (C + MPI)
#
#  make         version optimisée                    -> ./chaleur
#  make sequentiel   code séquentiel de référence (gcc, sans MPI) -> ./sequentiel <cas 1|2|3> [N] [dt] [Tf]
#  make plots   lance ./sequentiel 1, 2, 3 puis trace les solutions
#               (données : ../resultats/, figures : ../figures/, à côté de code/)
#  make debug   -O0 -g + AddressSanitizer / UBSan    (lancer avec ASAN_OPTIONS=detect_leaks=0)
#  make prof    instrumentation gprof (-pg)          (voir README : GMON_OUT_PREFIX)
#  make test    lance scripts/valider.sh
#  make test_echanges   test des communications (mpirun -np <N> ./test_echanges)
#  make clean   supprime build/, l'exécutable et les fichiers gmon
#
#  Après make debug ou make prof : make clean && make avant toute mesure de performance.
# =============================================================================

CC     = mpicc
# gnu11 : C11 + extensions POSIX (M_PI, mkdir, ...).
# -Wno-unused-parameter : seulement le temps de remplir le squelette (fonctions vides),
#                         à retirer une fois toutes les fonctions codées.
CFLAGS = -std=gnu11 -O3 -Wall -Wextra -Wno-unused-parameter
LDLIBS = -lm

CFLAGS_DEBUG = -std=gnu11 -O0 -g -Wall -Wextra -Wno-unused-parameter -fsanitize=address,undefined -fno-omit-frame-pointer

# main_sequentiel.c a son propre main : il est compilé à part (cible sequentiel).
SRC = $(filter-out src/main_sequentiel.c, $(wildcard src/*.c))
HDR = $(wildcard src/*.h)
OBJ = $(SRC:src/%.c=build/%.o)
EXE = chaleur

all: $(EXE)

$(EXE): $(OBJ)
	$(CC) $(CFLAGS) $(OBJ) -o $@ $(LDLIBS)

# Chaque objet dépend de tous les en-têtes : simple et sûr pour un petit projet.
build/%.o: src/%.c $(HDR) | build
	$(CC) $(CFLAGS) -c $< -o $@

build:
	mkdir -p build

debug:
	$(MAKE) clean
	$(MAKE) CFLAGS="$(CFLAGS_DEBUG)"

prof:
	$(MAKE) clean
	$(MAKE) CFLAGS="$(CFLAGS) -pg"

test: $(EXE)
	./scripts/valider.sh

# Test des communications seules (decomposition + schwarz) : mpirun -np <N> ./test_echanges
test_echanges: tests/test_echanges.c build/decomposition.o build/schwarz.o
	$(CC) $(CFLAGS) -Isrc $^ -o $@ $(LDLIBS)

# Dossiers de sortie, à côté de code/ : projet_parrallel/resultats et projet_parrallel/figures.
# Chemins absolus, déduits de l'emplacement de ce Makefile (indépendants du dossier courant).
PROJET            := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))..)
DOSSIER_RESULTATS := $(PROJET)/resultats

# Code séquentiel de référence, autonome (gcc, sans MPI) : ./sequentiel 1 | 2 | 3
CC_SEQ = gcc
sequentiel: src/main_sequentiel.c Makefile
	$(CC_SEQ) $(CFLAGS) -DDOSSIER_RESULTATS='"$(DOSSIER_RESULTATS)"' $< -o $@ $(LDLIBS)

# Calcul des trois cas en séquentiel puis tracé (scripts/plot_solutions.py -> ../figures/)
plots: sequentiel
	./sequentiel 1
	./sequentiel 2
	./sequentiel 3
	python3 scripts/plot_solutions.py

clean:
	rm -rf build $(EXE) sequentiel test_echanges gmon.out gmon.[0-9]*

.PHONY: all debug prof test plots clean
