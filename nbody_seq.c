#include "nbody_common.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int parse_arguments(int argc, char **argv, int *n, int *steps, double *dt)
{
    if (argc != 4) {
        fprintf(stderr, "Utilizare: %s <numar_corpuri> <numar_pasi> <dt>\n", argv[0]);
        fprintf(stderr, "Exemplu: %s 1000 100 0.01\n", argv[0]);
        return 0;
    }

    *n = atoi(argv[1]);
    *steps = atoi(argv[2]);
    *dt = atof(argv[3]);

    if (*n <= 0 || *steps <= 0 || *dt <= 0.0) {
        fprintf(stderr, "Argumente invalide. N, pasii si dt trebuie sa fie valori pozitive.\n");
        return 0;
    }

    return 1;
}

int main(int argc, char **argv)
{
    int n, steps;
    double dt;

    if (!parse_arguments(argc, argv, &n, &steps, &dt)) {
        return EXIT_FAILURE;
    }

    Body *bodies = malloc((size_t)n * sizeof(Body));
    if (!bodies) {
        fprintf(stderr, "Eroare la alocarea memoriei.\n");
        return EXIT_FAILURE;
    }

    if (n == 2) {
        init_two_body_orbit(bodies, n);
    } else {
        init_cluster(bodies, n);
    }

    compute_forces_range(bodies, n, 0, n, DEFAULT_EPSILON);

    double initial_energy =
        kinetic_energy_range(bodies, 0, n) +
        potential_energy_range(bodies, n, 0, n, DEFAULT_EPSILON);

    clock_t start_time = clock();

    for (int step = 1; step <= steps; step++) {
        leapfrog_half_kick_range(bodies, 0, n, dt);
        leapfrog_drift_range(bodies, 0, n, dt);
        compute_forces_range(bodies, n, 0, n, DEFAULT_EPSILON);
        leapfrog_half_kick_range(bodies, 0, n, dt);

    }

    clock_t end_time = clock();

    double final_energy =
        kinetic_energy_range(bodies, 0, n) +
        potential_energy_range(bodies, n, 0, n, DEFAULT_EPSILON);
    double drift = (final_energy - initial_energy) / initial_energy;

    printf("Simulare secventiala finalizata.\n");
    printf("Corpuri: %d, pasi: %d, dt: %.6f\n", n, steps, dt);
    printf("Timp executie: %.6f secunde\n", (double)(end_time - start_time) / CLOCKS_PER_SEC);
    printf("Energie initiala: %.10e\n", initial_energy);
    printf("Energie finala:   %.10e\n", final_energy);
    printf("Drift relativ:    %.10e\n", drift);
    print_sample(bodies, n);

    free(bodies);
    return EXIT_SUCCESS;
}
