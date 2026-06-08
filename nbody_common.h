#ifndef NBODY_COMMON_H
#define NBODY_COMMON_H

#include <stdio.h>

#define G 6.67430e-11
#define DEFAULT_EPSILON 1.0e3

typedef struct {
    double mass;
    double x, y, z;
    double vx, vy, vz;
    double fx, fy, fz;
} Body;

void init_two_body_orbit(Body *bodies, int n);
void init_cluster(Body *bodies, int n);
void compute_counts_displacements(int n, int size, int *counts, int *displs);
void compute_forces_range(Body *bodies, int n, int start, int count, double epsilon);
void leapfrog_half_kick_range(Body *bodies, int start, int count, double dt);
void leapfrog_drift_range(Body *bodies, int start, int count, double dt);
double kinetic_energy_range(const Body *bodies, int start, int count);
double potential_energy_range(const Body *bodies, int n, int start, int count, double epsilon);
void print_sample(const Body *bodies, int n);

#endif
