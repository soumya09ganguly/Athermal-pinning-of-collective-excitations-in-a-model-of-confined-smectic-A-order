#include "fk.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* C11 does not require the nonstandard M_PI macro. */
static const double pi = 3.141592653589793238462643383279502884;

static int valid_lattice(const Lattice1d *lattice) {
    return lattice && lattice->fields && lattice->n >= 2 &&
           lattice->n <= (size_t)LONG_MAX && lattice->periods > 0 &&
           isfinite(lattice->length) && lattice->length > 0.0;
}

static int valid_parameters(const FKParameters *parameters) {
    return parameters && isfinite(parameters->g) && parameters->g >= 0.0 &&
           isfinite(parameters->delta);
}

static int finite_state(const Lattice1d *lattice) {
    size_t i;
    for (i = 0; i < lattice->n; ++i) {
        if (!isfinite(lattice->fields[i].u) ||
            !isfinite(lattice->fields[i].v)) return 0;
    }
    return 1;
}

/* Reducing the phase first avoids overflow in 2*pi*u and keeps the
 * substrate exactly periodic at represented integer displacements. */
static double substrate_force(double u, double g) {
    return -(2.0 * pi) * g * sin((2.0 * pi) * remainder(u, 1.0));
}

static double substrate_curvature(double u, double g) {
    return (4.0 * pi * pi) * g * cos((2.0 * pi) * remainder(u, 1.0));
}

static double force_at(const Lattice1d *lattice, double g, size_t i) {
    const size_t n = lattice->n;
    const double charge = (double)winding_charge(lattice);
    const double u = lattice->fields[i].u;
    const double left = i ? lattice->fields[i - 1].u :
                           lattice->fields[n - 1].u - charge;
    const double right = i + 1 < n ? lattice->fields[i + 1].u :
                                    lattice->fields[0].u + charge;
    /* The mismatch cancels between the two adjoining spring forces. */
    return (right - u) - (u - left) + substrate_force(u, g);
}

int create_lattice(Lattice1d *lattice, size_t n, long periods) {
    Fields *fields;
    if (!lattice || n < 2 || n > (size_t)LONG_MAX || periods <= 0 ||
        n > SIZE_MAX / sizeof(*fields)) return -1;
    fields = calloc(n, sizeof(*fields));
    if (!fields) return -1;
    lattice->n = n;
    lattice->periods = periods;
    lattice->length = (double)periods;
    lattice->fields = fields;
    return 0;
}

void destroy_lattice(Lattice1d *lattice) {
    if (!lattice) return;
    free(lattice->fields);
    memset(lattice, 0, sizeof(*lattice));
}

long winding_charge(const Lattice1d *lattice) {
    assert(valid_lattice(lattice));
    return lattice->periods - (long)lattice->n;
}

double unwrapped_displacement(const Lattice1d *lattice, long index) {
    long cell, site, n;
    assert(valid_lattice(lattice));
    n = (long)lattice->n;
    cell = index / n;
    site = index % n;
    if (site < 0) {
        site += n;
        --cell;
    }
    return lattice->fields[(size_t)site].u +
           (double)cell * (double)winding_charge(lattice);
}

void initialize_uniform(Lattice1d *lattice, double phase) {
    size_t i;
    double slope;
    assert(valid_lattice(lattice) && isfinite(phase));
    slope = (double)winding_charge(lattice) / (double)lattice->n;
    for (i = 0; i < lattice->n; ++i) {
        lattice->fields[i].u = phase + slope * (double)i;
        lattice->fields[i].v = 0.0;
        lattice->fields[i].force = 0.0;
    }
}

int initialize_kink(Lattice1d *lattice, double g, double center) {
    size_t i;
    long charge;
    double inverse_width;
    if (!valid_lattice(lattice) || !isfinite(g) || g <= 0.0 ||
        !isfinite(center)) return -1;
    charge = winding_charge(lattice);
    if (charge != 1 && charge != -1) return -1;
    inverse_width = (2.0 * pi) * sqrt(g);
    if (!isfinite(inverse_width)) return -1;
    for (i = 0; i < lattice->n; ++i) {
        const double s = inverse_width * ((double)i - center);
        /* Equivalent to 2*atan(exp(s))/pi, with bounded exponent. */
        const double profile = s >= 0.0 ?
            1.0 - (2.0 / pi) * atan(exp(-s)) :
            (2.0 / pi) * atan(exp(s));
        lattice->fields[i].u = (double)charge * profile;
        lattice->fields[i].v = 0.0;
        lattice->fields[i].force = 0.0;
    }
    return 0;
}

FKEnergy compute_energy(const Lattice1d *lattice,
                        const FKParameters *parameters) {
    FKEnergy energy = {NAN, NAN, NAN, NAN};
    long double spring = 0.0L, reference_spring = 0.0L, substrate = 0.0L;
    size_t i;
    if (!valid_lattice(lattice) || !valid_parameters(parameters)) return energy;
    for (i = 0; i < lattice->n; ++i) {
        const double u = lattice->fields[i].u;
        const double next = i + 1 < lattice->n ? lattice->fields[i + 1].u :
            lattice->fields[0].u + (double)winding_charge(lattice);
        const long double bond = (long double)next - (long double)u;
        const long double extension = bond - (long double)parameters->delta;
        const double sine = sin(pi * remainder(u, 1.0));
        if (!isfinite(u) || !isfinite(next)) return energy;
        spring += 0.5L * extension * extension;
        reference_spring += 0.5L * bond * bond;
        /* 1-cos(2*pi*u) = 2*sin(pi*u)^2 avoids cancellation. */
        substrate += 2.0L * (long double)parameters->g * sine * sine;
    }
    energy.spring = (double)spring;
    energy.substrate = (double)substrate;
    energy.total = (double)(spring + substrate);
    energy.reference_relative = (double)(reference_spring + substrate -
        (long double)parameters->delta * winding_charge(lattice));
    return energy;
}

void compute_gradient(const Lattice1d *lattice,
                      const FKParameters *parameters, double *gradient) {
    size_t i;
    assert(valid_lattice(lattice) && valid_parameters(parameters) && gradient);
    for (i = 0; i < lattice->n; ++i)
        gradient[i] = -force_at(lattice, parameters->g, i);
}

void compute_forces(Lattice1d *lattice, const FKParameters *parameters) {
    size_t i;
    assert(valid_lattice(lattice) && valid_parameters(parameters));
    for (i = 0; i < lattice->n; ++i)
        lattice->fields[i].force = force_at(lattice, parameters->g, i);
}

void apply_hessian(const Lattice1d *lattice, const FKParameters *parameters,
                   const double *vector, double *result) {
    size_t i;
    assert(valid_lattice(lattice) && valid_parameters(parameters) &&
           vector && result && vector != result);
    for (i = 0; i < lattice->n; ++i) {
        const size_t left = i ? i - 1 : lattice->n - 1;
        const size_t right = i + 1 < lattice->n ? i + 1 : 0;
        result[i] = (2.0 + substrate_curvature(lattice->fields[i].u,
                     parameters->g)) * vector[i] - vector[left] - vector[right];
    }
}

void build_hessian(const Lattice1d *lattice, const FKParameters *parameters,
                   double *matrix) {
    size_t i;
    assert(valid_lattice(lattice) && valid_parameters(parameters) && matrix);
    assert(lattice->n <= SIZE_MAX / lattice->n / sizeof(*matrix));
    memset(matrix, 0, lattice->n * lattice->n * sizeof(*matrix));
    for (i = 0; i < lattice->n; ++i) {
        const size_t right = i + 1 < lattice->n ? i + 1 : 0;
        /* Assemble every physical bond separately: the n=2 ring has two
         * springs between its two particles, not a single off-diagonal. */
        matrix[i * lattice->n + i] += 1.0;
        matrix[right * lattice->n + right] += 1.0;
        matrix[i * lattice->n + right] -= 1.0;
        matrix[right * lattice->n + i] -= 1.0;
        matrix[i * lattice->n + i] +=
            substrate_curvature(lattice->fields[i].u, parameters->g);
    }
}

int create_rk4_workspace(const Lattice1d *lattice, RK4Workspace *workspace) {
    RK4Workspace created = {0};
    const size_t multiplier = 2;
    if (!valid_lattice(lattice) || !workspace ||
        lattice->n > SIZE_MAX / multiplier / sizeof(double)) return -1;
    if (create_lattice(&created.stage, lattice->n, lattice->periods)) return -1;
    created.k1 = calloc(multiplier * lattice->n, sizeof(double));
    created.k2 = calloc(multiplier * lattice->n, sizeof(double));
    created.k3 = calloc(multiplier * lattice->n, sizeof(double));
    created.k4 = calloc(multiplier * lattice->n, sizeof(double));
    if (!created.k1 || !created.k2 || !created.k3 || !created.k4) {
        destroy_rk4_workspace(&created);
        return -1;
    }
    *workspace = created;
    return 0;
}

void destroy_rk4_workspace(RK4Workspace *workspace) {
    if (!workspace) return;
    destroy_lattice(&workspace->stage);
    free(workspace->k1);
    free(workspace->k2);
    free(workspace->k3);
    free(workspace->k4);
    memset(workspace, 0, sizeof(*workspace));
}

static int derivative(Lattice1d *lattice, const FKParameters *parameters,
                      double *derivative_vector) {
    size_t i;
    if (!finite_state(lattice)) return -1;
    compute_forces(lattice, parameters);
    for (i = 0; i < lattice->n; ++i) {
        if (!isfinite(lattice->fields[i].force)) return -1;
        derivative_vector[2 * i] = lattice->fields[i].v;
        derivative_vector[2 * i + 1] = lattice->fields[i].force;
    }
    return 0;
}

static int set_stage(const Lattice1d *lattice, Lattice1d *stage,
                     const double *derivative_vector, double step) {
    size_t i;
    for (i = 0; i < lattice->n; ++i) {
        stage->fields[i].u = lattice->fields[i].u + step * derivative_vector[2 * i];
        stage->fields[i].v = lattice->fields[i].v + step * derivative_vector[2 * i + 1];
    }
    return finite_state(stage) ? 0 : -1;
}

int rk4_step(Lattice1d *lattice, const FKParameters *parameters,
             RK4Workspace *workspace, double dt) {
    size_t i;
    Lattice1d *stage;
    if (!valid_lattice(lattice) || !valid_parameters(parameters) ||
        !workspace || !isfinite(dt) || dt <= 0.0 ||
        !valid_lattice(&workspace->stage) ||
        workspace->stage.n != lattice->n ||
        workspace->stage.periods != lattice->periods ||
        !workspace->k1 || !workspace->k2 || !workspace->k3 || !workspace->k4)
        return -1;
    stage = &workspace->stage;
    if (derivative(lattice, parameters, workspace->k1) ||
        set_stage(lattice, stage, workspace->k1, 0.5 * dt) ||
        derivative(stage, parameters, workspace->k2) ||
        set_stage(lattice, stage, workspace->k2, 0.5 * dt) ||
        derivative(stage, parameters, workspace->k3) ||
        set_stage(lattice, stage, workspace->k3, dt) ||
        derivative(stage, parameters, workspace->k4)) return -1;
    for (i = 0; i < lattice->n; ++i) {
        stage->fields[i].u = lattice->fields[i].u + (dt / 6.0) *
            (workspace->k1[2 * i] + 2.0 * workspace->k2[2 * i] +
             2.0 * workspace->k3[2 * i] + workspace->k4[2 * i]);
        stage->fields[i].v = lattice->fields[i].v + (dt / 6.0) *
            (workspace->k1[2 * i + 1] + 2.0 * workspace->k2[2 * i + 1] +
             2.0 * workspace->k3[2 * i + 1] + workspace->k4[2 * i + 1]);
    }
    if (!finite_state(stage)) return -1;
    compute_forces(stage, parameters);
    for (i = 0; i < lattice->n; ++i)
        if (!isfinite(stage->fields[i].force)) return -1;
    memcpy(lattice->fields, stage->fields, lattice->n * sizeof(*lattice->fields));
    return 0;
}

static double verlet_candidate_u(const Fields *fields, double dt) {
    return fields->u + dt * (fields->v + (0.5 * dt) * fields->force);
}

int verlet_step(Lattice1d *lattice, const FKParameters *parameters, double dt) {
    size_t i;
    double charge;
    if (!valid_lattice(lattice) || !valid_parameters(parameters) ||
        !isfinite(dt) || dt <= 0.0 || !finite_state(lattice)) return -1;
    compute_forces(lattice, parameters);
    charge = (double)winding_charge(lattice);
    /* Preflight the complete new state without allocating or altering u,v.
     * Neighbors are evaluated at the same candidate time throughout. */
    for (i = 0; i < lattice->n; ++i) {
        const size_t left_index = i ? i - 1 : lattice->n - 1;
        const size_t right_index = i + 1 < lattice->n ? i + 1 : 0;
        const Fields *fields = &lattice->fields[i];
        const double u = verlet_candidate_u(fields, dt);
        const double left = verlet_candidate_u(&lattice->fields[left_index], dt) -
                            (i == 0 ? charge : 0.0);
        const double right = verlet_candidate_u(&lattice->fields[right_index], dt) +
                             (i + 1 == lattice->n ? charge : 0.0);
        const double force = (right - u) - (u - left) +
                             substrate_force(u, parameters->g);
        const double velocity = fields->v + (0.5 * dt) * fields->force +
                                (0.5 * dt) * force;
        if (!isfinite(fields->force) || !isfinite(u) || !isfinite(force) ||
            !isfinite(velocity)) return -1;
    }
    for (i = 0; i < lattice->n; ++i) {
        Fields *fields = &lattice->fields[i];
        fields->v += (0.5 * dt) * fields->force;
        fields->u += dt * fields->v;
    }
    compute_forces(lattice, parameters);
    for (i = 0; i < lattice->n; ++i)
        lattice->fields[i].v += (0.5 * dt) * lattice->fields[i].force;
    return 0;
}
