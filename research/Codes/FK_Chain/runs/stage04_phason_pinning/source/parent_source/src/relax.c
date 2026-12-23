#include "fk.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static double dot_product(const double *a, const double *b, size_t n) {
    double sum = 0.0;
    for (size_t i = 0; i < n; ++i) sum += a[i] * b[i];
    return sum;
}

static double maximum_abs(const double *a, size_t n) {
    double answer = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(a[i])) return INFINITY;
        answer = fmax(answer, fabs(a[i]));
    }
    return answer;
}

const char *relax_termination_name(FKRelaxTermination termination) {
    switch (termination) {
        case FK_RELAX_NOT_STARTED: return "not_started";
        case FK_RELAX_CONVERGED: return "converged";
        case FK_RELAX_ITERATION_LIMIT: return "iteration_limit";
        case FK_RELAX_LINE_SEARCH_FAILED: return "line_search_failed";
        case FK_RELAX_NONFINITE_STATE: return "nonfinite_state";
        case FK_RELAX_INVALID_INPUT: return "invalid_input";
        case FK_RELAX_ALLOCATION_FAILED: return "allocation_failed";
        case FK_RELAX_IO_ERROR: return "io_error";
    }
    return "unknown";
}

int relax_lbfgs(Lattice1d *lattice, const FKParameters *parameters,
                const FKRelaxOptions *options, FKRelaxResult *result,
                FILE *history_file) {
    if (!result) return 1;
    memset(result, 0, sizeof(*result));
    result->termination = FK_RELAX_INVALID_INPUT;
    if (!lattice || !lattice->fields || !parameters || !options ||
        lattice->n < 2 || lattice->n > (size_t)LONG_MAX ||
        lattice->periods <= 0 || !isfinite(lattice->length) ||
        lattice->length <= 0.0 || options->history == 0 ||
        !isfinite(options->force_tolerance) || options->force_tolerance <= 0.0 ||
        !isfinite(parameters->g) || parameters->g < 0.0 ||
        !isfinite(parameters->delta)) return 1;

    const size_t n = lattice->n, memory = options->history;
    if (n > SIZE_MAX / sizeof(double) || memory > SIZE_MAX / n ||
        memory * n > SIZE_MAX / sizeof(double)) return 1;
    for (size_t i = 0; i < n; ++i)
        if (!isfinite(lattice->fields[i].u) ||
            !isfinite(lattice->fields[i].v)) return 1;
    double *x = calloc(n, sizeof(*x));
    double *gradient = calloc(n, sizeof(*gradient));
    double *new_gradient = calloc(n, sizeof(*new_gradient));
    double *direction = calloc(n, sizeof(*direction));
    double *s = calloc(memory * n, sizeof(*s));
    double *y = calloc(memory * n, sizeof(*y));
    double *rho = calloc(memory, sizeof(*rho));
    double *alpha = calloc(memory, sizeof(*alpha));
    if (!x || !gradient || !new_gradient || !direction || !s || !y ||
        !rho || !alpha) {
        free(x); free(gradient); free(new_gradient); free(direction);
        free(s); free(y); free(rho); free(alpha);
        result->termination = FK_RELAX_ALLOCATION_FAILED;
        return 1;
    }

    double energy = compute_energy(lattice, parameters).total;
    compute_gradient(lattice, parameters, gradient);
    result->initial_energy = energy;
    result->evaluations = 1;
    result->termination = FK_RELAX_ITERATION_LIMIT;
    if (history_file && fprintf(history_file,
        "iteration,energy,max_force,step,evaluations,acceptance\n0,%.17g,%.17g,0,1,initial\n",
        energy, maximum_abs(gradient, n)) < 0) {
        result->termination = FK_RELAX_IO_ERROR;
        goto finish;
    }
    size_t used = 0, next = 0;

    for (size_t iteration = 0; iteration < options->max_iterations; ++iteration) {
        const double max_force = maximum_abs(gradient, n);
        if (isfinite(energy) && max_force <= options->force_tolerance) {
            result->converged = 1;
            break;
        }
        if (!isfinite(energy) || !isfinite(max_force)) {
            result->termination = FK_RELAX_NONFINITE_STATE;
            break;
        }

        /* The usual two-loop recursion, traversing the circular history
         * newest-to-oldest, then oldest-to-newest. No coordinate is fixed. */
        memcpy(direction, gradient, n * sizeof(*direction));
        for (size_t age = 0; age < used; ++age) {
            const size_t k = (next + memory - 1 - age) % memory;
            alpha[k] = rho[k] * dot_product(s + k*n, direction, n);
            for (size_t i = 0; i < n; ++i)
                direction[i] -= alpha[k] * y[k*n + i];
        }
        double scale = 1.0;
        if (used) {
            const size_t latest = (next + memory - 1) % memory;
            const double yy = dot_product(y + latest*n, y + latest*n, n);
            if (yy > 0.0)
                scale = dot_product(s + latest*n, y + latest*n, n) / yy;
            if (!isfinite(scale) || scale <= 0.0) scale = 1.0;
        }
        for (size_t i = 0; i < n; ++i) direction[i] *= scale;
        for (size_t age = used; age > 0; --age) {
            const size_t k = (next + memory - age) % memory;
            const double beta = rho[k] * dot_product(y + k*n, direction, n);
            for (size_t i = 0; i < n; ++i)
                direction[i] += (alpha[k] - beta) * s[k*n + i];
        }
        for (size_t i = 0; i < n; ++i) direction[i] = -direction[i];
        double slope = dot_product(gradient, direction, n);
        if (!isfinite(slope) || slope >= 0.0) {
            used = next = 0;
            for (size_t i = 0; i < n; ++i) direction[i] = -gradient[i];
            slope = -dot_product(gradient, gradient, n);
        }
        for (size_t i = 0; i < n; ++i) x[i] = lattice->fields[i].u;

        double step = 1.0, new_energy = energy;
        int accepted = 0;
        const char *acceptance = "none";
        for (unsigned trial = 0; trial < 60; ++trial) {
            for (size_t i = 0; i < n; ++i)
                lattice->fields[i].u = x[i] + step * direction[i];
            new_energy = compute_energy(lattice, parameters).total;
            result->evaluations++;
            if (isfinite(new_energy) &&
                new_energy <= energy + 1e-4 * step * slope) {
                compute_gradient(lattice, parameters, new_gradient);
                accepted = 1;
                acceptance = "armijo";
                break;
            }
            /* At a stationary point, changes in energy can be smaller than
             * summation roundoff. Permit that regime only with an independent
             * decrease of the gradient norm. This is recorded in the log. */
            const double slack = 8.0 * DBL_EPSILON * fmax(1.0, fabs(energy));
            if (isfinite(new_energy) && new_energy <= energy + slack) {
                compute_gradient(lattice, parameters, new_gradient);
                if (dot_product(new_gradient, new_gradient, n) <=
                    (1.0 - 1e-4 * step) * dot_product(gradient, gradient, n)) {
                    accepted = 1;
                    acceptance = "roundoff_gradient";
                    break;
                }
            }
            step *= 0.5;
        }
        if (!accepted) {
            for (size_t i = 0; i < n; ++i) lattice->fields[i].u = x[i];
            result->termination = FK_RELAX_LINE_SEARCH_FAILED;
            break;
        }
        /* Write directly into the oldest slot. Its old content has already
         * been consumed by the recursion above. */
        for (size_t i = 0; i < n; ++i) {
            s[next*n + i] = lattice->fields[i].u - x[i];
            y[next*n + i] = new_gradient[i] - gradient[i];
        }
        const double sy = dot_product(s + next*n, y + next*n, n);
        const double ss = dot_product(s + next*n, s + next*n, n);
        const double yy = dot_product(y + next*n, y + next*n, n);
        if (isfinite(sy) && sy > 1e-12 * sqrt(ss * yy) && sy > 0.0) {
            rho[next] = 1.0 / sy;
            next = (next + 1) % memory;
            if (used < memory) used++;
        } else {
            /* Bad curvature cannot supply a positive inverse Hessian. */
            used = next = 0;
        }
        memcpy(gradient, new_gradient, n * sizeof(*gradient));
        energy = new_energy;
        result->iterations = iteration + 1;
        if (history_file && fprintf(history_file, "%zu,%.17g,%.17g,%.17g,%zu,%s\n",
            result->iterations, energy, maximum_abs(gradient,n), step,
            result->evaluations,acceptance) < 0) {
            result->termination = FK_RELAX_IO_ERROR;
            goto finish;
        }
    }
    if (isfinite(energy) && maximum_abs(gradient,n) <= options->force_tolerance)
        result->converged = 1;

finish:
    compute_forces(lattice, parameters);
    result->final_energy = compute_energy(lattice, parameters).total;
    result->max_force = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(lattice->fields[i].force)) result->max_force = INFINITY;
        else result->max_force = fmax(result->max_force, fabs(lattice->fields[i].force));
    }
    if (!isfinite(result->final_energy) || !isfinite(result->max_force)) {
        result->converged = 0;
        result->termination = FK_RELAX_NONFINITE_STATE;
    } else if (result->max_force > options->force_tolerance) result->converged = 0;
    if (history_file && ferror(history_file)) {
        result->converged = 0;
        result->termination = FK_RELAX_IO_ERROR;
    }
    if (result->termination == FK_RELAX_IO_ERROR) result->converged = 0;
    if (result->converged) result->termination = FK_RELAX_CONVERGED;
    free(x); free(gradient); free(new_gradient); free(direction);
    free(s); free(y); free(rho); free(alpha);
    return result->converged ? 0 : 1;
}
