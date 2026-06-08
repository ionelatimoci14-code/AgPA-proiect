#include "nbody_common.h"

#include <math.h>
#include <stdio.h>

void compute_counts_displacements(int n, int size, int *counts, int *displs)
{
    int base = n / size;
    int rest = n % size;
    int offset = 0;

    for (int rank = 0; rank < size; rank++) {
        counts[rank] = base + (rank < rest ? 1 : 0);
        displs[rank] = offset;
        offset += counts[rank];
    }
}

void init_two_body_orbit(Body *bodies, int n)
{
    const double sun_mass = 1.989e30;
    const double earth_mass = 5.972e24;
    const double radius = 1.496e11;
    const double velocity = sqrt(G * sun_mass / radius);

    for (int i = 0; i < n; i++) {
        bodies[i].mass = 1.0e20;
        bodies[i].x = (double)(i + 1) * 1.0e8;
        bodies[i].y = 0.0;
        bodies[i].z = 0.0;
        bodies[i].vx = 0.0;
        bodies[i].vy = 0.0;
        bodies[i].vz = 0.0;
        bodies[i].fx = bodies[i].fy = bodies[i].fz = 0.0;
    }

    if (n >= 1) {
        bodies[0].mass = sun_mass;
        bodies[0].x = 0.0;
        bodies[0].y = 0.0;
        bodies[0].z = 0.0;
    }

    if (n >= 2) {
        bodies[1].mass = earth_mass;
        bodies[1].x = radius;
        bodies[1].y = 0.0;
        bodies[1].z = 0.0;
        bodies[1].vx = 0.0;
        bodies[1].vy = velocity;
        bodies[1].vz = 0.0;
    }
}

void init_cluster(Body *bodies, int n)
{
    for (int i = 0; i < n; i++) {
        double a = (double)((i * 37) % 1000) / 1000.0;
        double b = (double)((i * 53) % 1000) / 1000.0;
        double c = (double)((i * 97) % 1000) / 1000.0;

        bodies[i].mass = 5.0e20 + (double)(i % 50) * 1.0e18;
        bodies[i].x = (a - 0.5) * 1.0e9;
        bodies[i].y = (b - 0.5) * 1.0e9;
        bodies[i].z = (c - 0.5) * 1.0e9;
        bodies[i].vx = (b - 0.5) * 20.0;
        bodies[i].vy = (c - 0.5) * 20.0;
        bodies[i].vz = (a - 0.5) * 20.0;
        bodies[i].fx = bodies[i].fy = bodies[i].fz = 0.0;
    }
}

void compute_forces_range(Body *bodies, int n, int start, int count, double epsilon)
{
    double softening = epsilon * epsilon;

    for (int i = start; i < start + count; i++) {
        double fx = 0.0;
        double fy = 0.0;
        double fz = 0.0;

        for (int j = 0; j < n; j++) {
            if (i == j) {
                continue;
            }

            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double dz = bodies[j].z - bodies[i].z;
            double r2 = dx * dx + dy * dy + dz * dz + softening;
            double inv_r = 1.0 / sqrt(r2);
            double inv_r3 = inv_r * inv_r * inv_r;
            double factor = G * bodies[i].mass * bodies[j].mass * inv_r3;

            fx += factor * dx;
            fy += factor * dy;
            fz += factor * dz;
        }

        bodies[i].fx = fx;
        bodies[i].fy = fy;
        bodies[i].fz = fz;
    }
}

void leapfrog_half_kick_range(Body *bodies, int start, int count, double dt)
{
    for (int i = start; i < start + count; i++) {
        bodies[i].vx += 0.5 * dt * bodies[i].fx / bodies[i].mass;
        bodies[i].vy += 0.5 * dt * bodies[i].fy / bodies[i].mass;
        bodies[i].vz += 0.5 * dt * bodies[i].fz / bodies[i].mass;
    }
}

void leapfrog_drift_range(Body *bodies, int start, int count, double dt)
{
    for (int i = start; i < start + count; i++) {
        bodies[i].x += dt * bodies[i].vx;
        bodies[i].y += dt * bodies[i].vy;
        bodies[i].z += dt * bodies[i].vz;
    }
}

double kinetic_energy_range(const Body *bodies, int start, int count)
{
    double kinetic = 0.0;

    for (int i = start; i < start + count; i++) {
        double v2 = bodies[i].vx * bodies[i].vx + bodies[i].vy * bodies[i].vy + bodies[i].vz * bodies[i].vz;
        kinetic += 0.5 * bodies[i].mass * v2;
    }

    return kinetic;
}

double potential_energy_range(const Body *bodies, int n, int start, int count, double epsilon)
{
    double potential = 0.0;
    double softening = epsilon * epsilon;

    for (int i = start; i < start + count; i++) {
        for (int j = i + 1; j < n; j++) {
            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double dz = bodies[j].z - bodies[i].z;
            double r = sqrt(dx * dx + dy * dy + dz * dz + softening);
            potential -= G * bodies[i].mass * bodies[j].mass / r;
        }
    }

    return potential;
}

void print_sample(const Body *bodies, int n)
{
    int limit = n < 5 ? n : 5;

    printf("Primele %d corpuri:\n", limit);
    for (int i = 0; i < limit; i++) {
        printf(
            "%d: pos=(%.6e, %.6e, %.6e), vel=(%.6e, %.6e, %.6e), mass=%.6e\n",
            i,
            bodies[i].x,
            bodies[i].y,
            bodies[i].z,
            bodies[i].vx,
            bodies[i].vy,
            bodies[i].vz,
            bodies[i].mass
        );
    }
}
