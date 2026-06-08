#include "nbody_common.h"

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>

static int parse_arguments(int argc, char **argv, int rank, int *n, int *steps, double *dt)
{
    if (argc != 4) {
        if (rank == 0) {
            fprintf(stderr, "Utilizare: %s <numar_corpuri> <numar_pasi> <dt>\n", argv[0]);
            fprintf(stderr, "Exemplu: mpiexec -n 4 %s 1000 100 0.01\n", argv[0]);
        }
        return 0;
    }

    *n = atoi(argv[1]);
    *steps = atoi(argv[2]);
    *dt = atof(argv[3]);

    if (*n <= 0 || *steps <= 0 || *dt <= 0.0) {
        if (rank == 0) {
            fprintf(stderr, "Argumente invalide. N, pasii si dt trebuie sa fie valori pozitive.\n");
        }
        return 0;
    }

    return 1;
}

static void make_byte_counts(int size, const int *body_counts, const int *body_displs, int *byte_counts, int *byte_displs)
{
    for (int i = 0; i < size; i++) {
        byte_counts[i] = body_counts[i] * (int)sizeof(Body);
        byte_displs[i] = body_displs[i] * (int)sizeof(Body);
    }
}

static void gather_bodies(Body *bodies, int start, int local_n, const int *byte_counts, const int *byte_displs)
{
    MPI_Allgatherv(
        bodies + start,
        local_n * (int)sizeof(Body),
        MPI_BYTE,
        bodies,
        byte_counts,
        byte_displs,
        MPI_BYTE,
        MPI_COMM_WORLD
    );
}

int main(int argc, char **argv)
{
    int rank, size;
    int n, steps;
    double dt;

    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (!parse_arguments(argc, argv, rank, &n, &steps, &dt)) {
        MPI_Finalize();
        return EXIT_FAILURE;
    }

    int *body_counts = malloc((size_t)size * sizeof(int));
    int *body_displs = malloc((size_t)size * sizeof(int));
    int *byte_counts = malloc((size_t)size * sizeof(int));
    int *byte_displs = malloc((size_t)size * sizeof(int));
    Body *bodies = malloc((size_t)n * sizeof(Body));

    if (!body_counts || !body_displs || !byte_counts || !byte_displs || !bodies) {
        if (rank == 0) {
            fprintf(stderr, "Eroare la alocarea memoriei.\n");
        }
        free(body_counts);
        free(body_displs);
        free(byte_counts);
        free(byte_displs);
        free(bodies);
        MPI_Finalize();
        return EXIT_FAILURE;
    }

    compute_counts_displacements(n, size, body_counts, body_displs);
    make_byte_counts(size, body_counts, body_displs, byte_counts, byte_displs);

    int local_n = body_counts[rank];
    int start = body_displs[rank];

    if (rank == 0) {
        if (n == 2) {
            init_two_body_orbit(bodies, n);
        } else {
            init_cluster(bodies, n);
        }
    }

    MPI_Bcast(bodies, n * (int)sizeof(Body), MPI_BYTE, 0, MPI_COMM_WORLD);

    compute_forces_range(bodies, n, start, local_n, DEFAULT_EPSILON);
    gather_bodies(bodies, start, local_n, byte_counts, byte_displs);

    double local_initial_energy =
        kinetic_energy_range(bodies, start, local_n) +
        potential_energy_range(bodies, n, start, local_n, DEFAULT_EPSILON);
    double initial_energy = 0.0;
    MPI_Reduce(&local_initial_energy, &initial_energy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    MPI_Barrier(MPI_COMM_WORLD);
    double start_time = MPI_Wtime();

    for (int step = 1; step <= steps; step++) {
        leapfrog_half_kick_range(bodies, start, local_n, dt);
        leapfrog_drift_range(bodies, start, local_n, dt);
        gather_bodies(bodies, start, local_n, byte_counts, byte_displs);

        compute_forces_range(bodies, n, start, local_n, DEFAULT_EPSILON);
        gather_bodies(bodies, start, local_n, byte_counts, byte_displs);

        leapfrog_half_kick_range(bodies, start, local_n, dt);
        gather_bodies(bodies, start, local_n, byte_counts, byte_displs);

    }

    MPI_Barrier(MPI_COMM_WORLD);
    double end_time = MPI_Wtime();

    double local_final_energy =
        kinetic_energy_range(bodies, start, local_n) +
        potential_energy_range(bodies, n, start, local_n, DEFAULT_EPSILON);
    double final_energy = 0.0;
    MPI_Reduce(&local_final_energy, &final_energy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        double drift = (final_energy - initial_energy) / initial_energy;

        printf("Simulare MPI N-Body finalizata.\n");
        printf("Corpuri: %d, pasi: %d, dt: %.6f, procese: %d\n", n, steps, dt, size);
        printf("Timp executie: %.6f secunde\n", end_time - start_time);
        printf("Energie initiala: %.10e\n", initial_energy);
        printf("Energie finala:   %.10e\n", final_energy);
        printf("Drift relativ:    %.10e\n", drift);
        print_sample(bodies, n);

    }

    free(body_counts);
    free(body_displs);
    free(byte_counts);
    free(byte_displs);
    free(bodies);

    MPI_Finalize();
    return EXIT_SUCCESS;
}
