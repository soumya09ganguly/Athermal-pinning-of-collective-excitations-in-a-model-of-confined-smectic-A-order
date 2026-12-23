#ifndef FK_H
#define FK_H

#include <assert.h>
#include <stddef.h>
#include <stdio.h>

/* Reduced units: length b, energy K*b*b, time sqrt(m/K).
 * Physical dimensionless position is X_i = i + u_i. */
typedef struct { double u, v, force; } Fields;
typedef struct {
    size_t n;
    long periods;
    double length;
    Fields *fields;
} Lattice1d;
typedef struct { double g, delta; } FKParameters;
typedef struct {
    double spring, substrate, total, reference_relative;
} FKEnergy;
typedef struct {
    Lattice1d stage;
    double *k1, *k2, *k3, *k4;
} RK4Workspace;
typedef struct {
    size_t max_iterations, history;
    double force_tolerance;
} FKRelaxOptions;
typedef enum {
    FK_RELAX_NOT_STARTED = 0,
    FK_RELAX_CONVERGED,
    FK_RELAX_ITERATION_LIMIT,
    FK_RELAX_LINE_SEARCH_FAILED,
    FK_RELAX_NONFINITE_STATE,
    FK_RELAX_INVALID_INPUT,
    FK_RELAX_ALLOCATION_FAILED,
    FK_RELAX_IO_ERROR
} FKRelaxTermination;
typedef struct {
    int converged;
    size_t iterations, evaluations;
    double max_force, initial_energy, final_energy;
    FKRelaxTermination termination;
} FKRelaxResult;

static inline Fields *get_fields(Lattice1d *lattice, size_t i) {
    assert(lattice && lattice->fields && i < lattice->n);
    return &lattice->fields[i];
}
static inline const Fields *get_fields_readonly(const Lattice1d *lattice, size_t i) {
    assert(lattice && lattice->fields && i < lattice->n);
    return &lattice->fields[i];
}

/* Return 0 on success. Destruction accepts a zero-initialized object. */
int create_lattice(Lattice1d *lattice, size_t n, long periods);
void destroy_lattice(Lattice1d *lattice);
long winding_charge(const Lattice1d *lattice);
double unwrapped_displacement(const Lattice1d *lattice, long index);
void initialize_uniform(Lattice1d *lattice, double phase);
/* Single continuum kink/antikink seed, requires |M-N|=1 and g>0. */
int initialize_kink(Lattice1d *lattice, double g, double center);
FKEnergy compute_energy(const Lattice1d *lattice, const FKParameters *parameters);
void compute_gradient(const Lattice1d *lattice, const FKParameters *parameters,
                      double *gradient);
void compute_forces(Lattice1d *lattice, const FKParameters *parameters);
/* Input and output vectors must not alias. Matrix is row-major n*n. */
void apply_hessian(const Lattice1d *lattice, const FKParameters *parameters,
                   const double *vector, double *result);
void build_hessian(const Lattice1d *lattice, const FKParameters *parameters,
                   double *matrix);
int create_rk4_workspace(const Lattice1d *lattice, RK4Workspace *workspace);
void destroy_rk4_workspace(RK4Workspace *workspace);
int rk4_step(Lattice1d *lattice, const FKParameters *parameters,
             RK4Workspace *workspace, double dt);
int verlet_step(Lattice1d *lattice, const FKParameters *parameters, double dt);

/* Analytic gradient, full-state limited-memory BFGS, Armijo backtracking.
 * history_file may be NULL; otherwise write a CSV header and iteration log.
 * Return 0 only on convergence; result records solver termination state. */
int relax_lbfgs(Lattice1d *lattice, const FKParameters *parameters,
                const FKRelaxOptions *options, FKRelaxResult *result,
                FILE *history_file);
const char *relax_termination_name(FKRelaxTermination termination);

#endif
