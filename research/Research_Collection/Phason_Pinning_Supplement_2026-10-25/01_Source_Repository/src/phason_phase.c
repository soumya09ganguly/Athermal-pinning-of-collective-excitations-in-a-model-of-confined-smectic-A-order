#define _POSIX_C_SOURCE 200809L
#include "fk.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

/* A single-attempt driver. Campaign orchestration and Hessian classification
 * are deliberately outside this program: a small gradient is stationarity,
 * not a certificate of stability or global optimality.
 * This separate driver minimizes under one fixed-mean constraint and records
 * constrained energy corrugation, not a verified transition-path barrier. */
typedef struct {
    size_t n;
    long j, periods;
    FKParameters parameters;
    FKRelaxOptions relaxation;
    const char *input, *output;
    int evaluate_only;
    double target_mean;
} Arguments;

typedef struct {
    FKEnergy energy;
    double max_force, rms_force, min_bond, max_bond, winding_error;
    double mean_u, mean_constraint_error, gradient_mean, projected_max_force;
} Summary;

static const double pi = 3.141592653589793238462643383279502884;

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

const char *phase_termination_name(FKRelaxTermination termination) {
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


/* Orthogonal projection onto the fixed-mean affine plane. Long-double sums
 * reduce loss of the constraint when profiles contain many wrapped wells.
 * The saved error exposes the remaining binary64 coordinate rounding. */
static void enforce_mean(Lattice1d *lattice, double target) {
    for(unsigned pass=0;pass<3;++pass) {
        long double mean=0.0L;
        for(size_t i=0;i<lattice->n;++i) mean+=(long double)lattice->fields[i].u;
        mean/=(long double)lattice->n;
        const long double correction=(long double)target-mean;
        for(size_t i=0;i<lattice->n;++i)
            lattice->fields[i].u=(double)((long double)lattice->fields[i].u+correction);
    }
}
static void project_zero_mean(double *vector,size_t n) {
    long double mean=0.0L;
    for(size_t i=0;i<n;++i) mean+=(long double)vector[i];
    mean/=(long double)n;
    for(size_t i=0;i<n;++i) vector[i]=(double)((long double)vector[i]-mean);
}
static void projected_gradient(const Lattice1d *lattice,
                               const FKParameters *p,double *gradient) {
    compute_gradient(lattice,p,gradient);
    project_zero_mean(gradient,lattice->n);
}
static int phase_relax_lbfgs(Lattice1d *lattice, const FKParameters *parameters,
                const FKRelaxOptions *options, FKRelaxResult *result,
                FILE *history_file, double target_mean) {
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

    enforce_mean(lattice,target_mean);
    double energy = compute_energy(lattice, parameters).total;
    projected_gradient(lattice, parameters, gradient);
    result->initial_energy = energy;
    result->evaluations = 1;
    result->termination = FK_RELAX_ITERATION_LIMIT;
    if (history_file && fprintf(history_file,
        "iteration,energy,projected_max_force,step,evaluations,acceptance\n0,%.17g,%.17g,0,1,initial\n",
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
         * newest-to-oldest, then oldest-to-newest in the zero-mean tangent space. */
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
        project_zero_mean(direction,n);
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
            enforce_mean(lattice,target_mean);
            new_energy = compute_energy(lattice, parameters).total;
            result->evaluations++;
            if (isfinite(new_energy) &&
                new_energy <= energy + 1e-4 * step * slope) {
                projected_gradient(lattice, parameters, new_gradient);
                accepted = 1;
                acceptance = "armijo";
                break;
            }
            /* At a stationary point, changes in energy can be smaller than
             * summation roundoff. Permit that regime only with an independent
             * decrease of the gradient norm. This is recorded in the log. */
            const double slack = 8.0 * DBL_EPSILON * fmax(1.0, fabs(energy));
            if (isfinite(new_energy) && new_energy <= energy + slack) {
                projected_gradient(lattice, parameters, new_gradient);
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
    projected_gradient(lattice,parameters,gradient);
    result->max_force = maximum_abs(gradient,n);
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

static void usage(FILE *stream, const char *program) {
    fprintf(stream,
        "Usage: %s --n N --j J --g G --target-mean U --input FILE --output EMPTY_DIRECTORY\n"
        "       [--delta D] [--tolerance T] [--max-iterations I] [--history H]\n"
        "The target is the mean unwrapped displacement, not a fixed particle.\n"
        "Input: CSV with header index,u and exactly N ordered finite rows.\n"
        "Defaults: delta=0, tolerance=1e-10, max-iterations=20000, history=12.\n"
        "Exit: 0 converged/evaluated; 2 valid unconverged result; 1 input/I/O/\n"
        "      allocation or nonfinite numerical failure. Existing files are\n"
        "      never overwritten. The output directory must already exist.\n",
        program);
}

static int parse_size(const char *text, size_t *answer) {
    if (!text || !*text) return -1;
    for (const char *p = text; *p; ++p)
        if (*p < '0' || *p > '9') return -1;
    errno = 0;
    char *end = NULL;
    const uintmax_t value = strtoumax(text, &end, 10);
    if (errno || !end || *end || value > SIZE_MAX) return -1;
    *answer = (size_t)value;
    return 0;
}

static int parse_long(const char *text, long *answer) {
    if (!text || !*text) return -1;
    const char *p = text;
    if (*p == '+' || *p == '-') ++p;
    if (!*p) return -1;
    for (; *p; ++p) if (*p < '0' || *p > '9') return -1;
    errno = 0;
    char *end = NULL;
    const long value = strtol(text, &end, 10);
    if (errno || !end || *end) return -1;
    *answer = value;
    return 0;
}

static int parse_double(const char *text, double *answer) {
    if (!text || !*text) return -1;
    errno = 0;
    char *end = NULL;
    const double value = strtod(text, &end);
    if (errno || !end || end == text || *end || !isfinite(value)) return -1;
    *answer = value;
    return 0;
}

static int arguments(int argc, char **argv, Arguments *a) {
    enum { N, J, G, DELTA, INPUT, OUTPUT, TOLERANCE, ITERATIONS, HISTORY,
           EVALUATE, TARGET, OPTION_COUNT };
    static const char *names[OPTION_COUNT] = {
        "--n", "--j", "--g", "--delta", "--input", "--output", "--tolerance",
        "--max-iterations", "--history", "--evaluate-only", "--target-mean"
    };
    unsigned seen = 0;
    *a = (Arguments){0,0,0,{0.0,0.0},{20000,12,1e-10},NULL,NULL,0,0.0};
    for (int i = 1; i < argc; ++i) {
        int key = -1;
        for (int k = 0; k < OPTION_COUNT; ++k)
            if (strcmp(argv[i], names[k]) == 0) { key = k; break; }
        if (key < 0 || (seen & (1u << key))) {
            fprintf(stderr, "Unknown or repeated option: %s\n", argv[i]);
            return -1;
        }
        seen |= 1u << key;
        if (key == EVALUATE) { a->evaluate_only = 1; continue; }
        if (++i == argc) { fprintf(stderr,"Missing option value.\n"); return -1; }
        int invalid = 0;
        switch (key) {
            case TARGET: invalid = parse_double(argv[i], &a->target_mean); break;
            case N: invalid = parse_size(argv[i], &a->n); break;
            case J: invalid = parse_long(argv[i], &a->j); break;
            case G: invalid = parse_double(argv[i], &a->parameters.g); break;
            case DELTA: invalid = parse_double(argv[i], &a->parameters.delta); break;
            case INPUT: a->input = argv[i]; break;
            case OUTPUT: a->output = argv[i]; break;
            case TOLERANCE:
                invalid = parse_double(argv[i], &a->relaxation.force_tolerance); break;
            case ITERATIONS:
                invalid = parse_size(argv[i], &a->relaxation.max_iterations); break;
            case HISTORY: invalid = parse_size(argv[i], &a->relaxation.history); break;
        }
        if (invalid) { fprintf(stderr,"Invalid value for %s.\n",names[key]); return -1; }
    }
    const unsigned required = (1u<<N)|(1u<<J)|(1u<<G)|(1u<<INPUT)|(1u<<OUTPUT)|(1u<<TARGET);
    if ((seen & required) != required || a->n < 2 || a->n > (size_t)LONG_MAX ||
        a->n > SIZE_MAX / sizeof(Fields) || a->parameters.g < 0.0 ||
        a->relaxation.force_tolerance <= 0.0 || a->relaxation.history == 0 ||
        a->relaxation.history > SIZE_MAX / a->n / sizeof(double) ||
        (a->j > 0 && (long)a->n > LONG_MAX-a->j)) {
        fprintf(stderr,"Missing required options or out-of-range parameters.\n");
        return -1;
    }
    a->periods = (long)a->n + a->j;
    if (a->periods <= 0) { fprintf(stderr,"M=N+j must be positive.\n"); return -1; }
    return 0;
}

static void strip_eol(char *line) {
    const size_t n = strlen(line);
    if (n && line[n-1] == '\n') line[n-1] = '\0';
    const size_t m = strlen(line);
    if (m && line[m-1] == '\r') line[m-1] = '\0';
}

static int load_input(const char *path, Lattice1d *lattice) {
    FILE *file = fopen(path,"r");
    if (!file) { perror(path); return -1; }
    char *line = NULL;
    size_t capacity = 0;
    int status = -1;
    ssize_t length = getline(&line,&capacity,file);
    if (length < 0 || memchr(line,'\0',(size_t)length)) goto finish;
    strip_eol(line);
    if (strcmp(line,"index,u") != 0) goto finish;
    for (size_t i = 0; i < lattice->n; ++i) {
        length = getline(&line,&capacity,file);
        if (length < 0 || memchr(line,'\0',(size_t)length)) goto finish;
        strip_eol(line);
        char *comma = strchr(line,',');
        if (!comma || strchr(comma+1,',')) goto finish;
        *comma = '\0';
        size_t index;
        double displacement;
        if (parse_size(line,&index) || index != i ||
            parse_double(comma+1,&displacement)) goto finish;
        lattice->fields[i].u = displacement;
        lattice->fields[i].v = 0.0;
    }
    if (getline(&line,&capacity,file) >= 0 || ferror(file)) goto finish;
    status = 0;
finish:
    free(line);
    if (fclose(file)) status = -1;
    if (status) fprintf(stderr,"Invalid input CSV: expected index,u and exactly %zu finite ordered rows.\n",lattice->n);
    return status;
}

static int empty_directory(const char *path) {
    DIR *directory = opendir(path);
    if (!directory) { perror(path); return -1; }
    errno = 0;
    struct dirent *entry;
    int status = 0;
    while ((entry = readdir(directory))) {
        if (strcmp(entry->d_name,".") && strcmp(entry->d_name,"..")) {
            fprintf(stderr,"Output directory must be empty: %s\n",path);
            status = -1;
            break;
        }
    }
    if (!entry && errno) status = -1;
    if (closedir(directory)) status = -1;
    return status;
}

static FILE *exclusive_output(const char *directory, const char *name) {
    const size_t a = strlen(directory), b = strlen(name);
    if (a > SIZE_MAX-b-2) { errno = ENAMETOOLONG; return NULL; }
    char *path = malloc(a+b+2);
    if (!path) return NULL;
    (void)snprintf(path,a+b+2,"%s/%s",directory,name);
    int descriptor = open(path,O_WRONLY|O_CREAT|O_EXCL,0666);
    if (descriptor < 0) { perror(path); free(path); return NULL; }
    FILE *file = fdopen(descriptor,"w");
    if (!file) { perror(path); (void)close(descriptor); }
    free(path);
    return file;
}

static int summarize(Lattice1d *lattice, const FKParameters *p, Summary *s, double target_mean) {
    *s = (Summary){0};
    s->energy = compute_energy(lattice,p);
    if (!isfinite(s->energy.total) || !isfinite(s->energy.spring) ||
        !isfinite(s->energy.substrate) || !isfinite(s->energy.reference_relative))
        return -1;
    compute_forces(lattice,p);
    long double force_squared = 0.0L, winding = 0.0L;
    s->min_bond = INFINITY;
    s->max_bond = -INFINITY;
    for (size_t i = 0; i < lattice->n; ++i) {
        const double u = lattice->fields[i].u;
        const double next = i+1 < lattice->n ? lattice->fields[i+1].u :
            lattice->fields[0].u + (double)winding_charge(lattice);
        const long double strain = (long double)next-(long double)u;
        const double bond = (double)(1.0L+strain);
        const double force = lattice->fields[i].force;
        const double x = (double)i+u;
        if (!isfinite(u) || !isfinite(next) || !isfinite(bond) ||
            !isfinite(force) || !isfinite(x)) return -1;
        s->min_bond = fmin(s->min_bond,bond);
        s->max_bond = fmax(s->max_bond,bond);
        s->max_force = fmax(s->max_force,fabs(force));
        force_squared += (long double)force*force;
        winding += strain;
    }
    s->rms_force = (double)sqrtl(force_squared/(long double)lattice->n);
    s->winding_error = (double)(winding-(long double)winding_charge(lattice));
    long double mean_u=0.0L, gradient_mean=0.0L;
    for(size_t i=0;i<lattice->n;++i) {
        mean_u+=(long double)lattice->fields[i].u;
        gradient_mean-=(long double)lattice->fields[i].force;
    }
    mean_u/=(long double)lattice->n;
    gradient_mean/=(long double)lattice->n;
    s->mean_u=(double)mean_u;
    s->mean_constraint_error=(double)(mean_u-(long double)target_mean);
    s->gradient_mean=(double)gradient_mean;
    for(size_t i=0;i<lattice->n;++i)
        s->projected_max_force=fmax(s->projected_max_force,
            fabs((double)(-(long double)lattice->fields[i].force-gradient_mean)));
    return isfinite(s->rms_force) && isfinite(s->winding_error) &&
        isfinite(s->projected_max_force) && isfinite(s->mean_u) ? 0 : -1;
}

static int write_state(FILE *file, const Lattice1d *lattice, const FKParameters *p) {
    if (fprintf(file,"index,u,x,bond,force,spring_energy,substrate_energy\n") < 0)
        return -1;
    for (size_t i = 0; i < lattice->n; ++i) {
        const double u = lattice->fields[i].u;
        const double next = i+1 < lattice->n ? lattice->fields[i+1].u :
            lattice->fields[0].u + (double)winding_charge(lattice);
        const long double strain = (long double)next-(long double)u;
        const long double extension = strain-(long double)p->delta;
        const double sine = sin(pi*remainder(u,1.0));
        const double spring = (double)(0.5L*extension*extension);
        const double substrate = (double)(2.0L*(long double)p->g*sine*sine);
        if (!isfinite(spring) || !isfinite(substrate) ||
            fprintf(file,"%zu,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",i,u,
                (double)i+u,(double)(1.0L+strain),lattice->fields[i].force,
                spring,substrate) < 0) return -1;
    }
    return ferror(file) ? -1 : 0;
}

static int write_result(FILE *file, const Arguments *a, const Summary *s,
                        const FKRelaxResult *r, double initial_energy) {
    const char *termination = a->evaluate_only ? "evaluated" :
        phase_termination_name(r->termination);
    const int converged = a->evaluate_only ?
        s->projected_max_force <= a->relaxation.force_tolerance : r->converged;
    long abs_j=a->j < 0 ? -a->j : a->j;
    long gcd=(long)a->n;
    while(abs_j) {long rem=gcd%abs_j; gcd=abs_j; abs_j=rem;}
    return fprintf(file,
        "{\n  \"schema_version\": 1,\n  \"N\": %zu,\n  \"M\": %ld,\n  \"j\": %ld,\n"
        "  \"g\": %.17g,\n  \"delta\": %.17g,\n  \"evaluate_only\": %s,\n"
        "  \"force_tolerance\": %.17g,\n  \"max_iterations\": %zu,\n"
        "  \"history\": %zu,\n  \"converged\": %s,\n  \"termination\": \"%s\",\n"
        "  \"iterations\": %zu,\n  \"evaluations\": %zu,\n"
        "  \"max_force\": %.17g,\n  \"rms_force\": %.17g,\n"
        "  \"initial_energy\": %.17g,\n  \"energy\": %.17g,\n"
        "  \"spring\": %.17g,\n  \"substrate\": %.17g,\n"
        "  \"reference_relative\": %.17g,\n  \"min_bond\": %.17g,\n"
        "  \"max_bond\": %.17g,\n  \"winding_error\": %.17g,\n"
        "  \"constraint\": \"fixed_mean_unwrapped_displacement\",\n"
        "  \"energy_interpretation\": \"relaxed_constrained_corrugation_not_transition_path_barrier\",\n"
        "  \"target_mean\": %.17g,\n  \"mean_u\": %.17g,\n"
        "  \"mean_constraint_error\": %.17g,\n"
        "  \"gradient_mean\": %.17g,\n"
        "  \"uniform_force\": %.17g,\n"
        "  \"lagrange_multiplier_dE_dmean\": %.17g,\n"
        "  \"projected_max_force\": %.17g,\n"
        "  \"mean_phase_symmetry_period\": %.17g,\n"
        "  \"energy_per_particle\": %.17g\n}\n",
        a->n,a->periods,a->j,a->parameters.g,a->parameters.delta,
        a->evaluate_only ? "true" : "false",a->relaxation.force_tolerance,
        a->relaxation.max_iterations,a->relaxation.history,
        converged ? "true" : "false",termination,r->iterations,r->evaluations,
        s->max_force,s->rms_force,initial_energy,s->energy.total,s->energy.spring,
        s->energy.substrate,s->energy.reference_relative,s->min_bond,s->max_bond,
        s->winding_error,a->target_mean,s->mean_u,
        s->mean_constraint_error,s->gradient_mean,-s->gradient_mean,
        (double)a->n*s->gradient_mean,s->projected_max_force,
        (double)gcd/(double)a->n,s->energy.total/(double)a->n) < 0 ? -1 : 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1],"--help") == 0) { usage(stdout,argv[0]); return 0; }
    Arguments a;
    if (arguments(argc,argv,&a)) { usage(stderr,argv[0]); return 1; }
    Lattice1d lattice = {0};
    FILE *initial = NULL, *final = NULL, *history = NULL, *result = NULL;
    int status = 1;
    if (empty_directory(a.output) || create_lattice(&lattice,a.n,a.periods)) {
        fprintf(stderr,"Unable to initialize the requested attempt.\n"); goto finish;
    }
    if (load_input(a.input,&lattice)) goto finish;
    enforce_mean(&lattice,a.target_mean);
    Summary first, last;
    if (summarize(&lattice,&a.parameters,&first,a.target_mean)) {
        fprintf(stderr,"Initial state has nonfinite energy, force, or geometry.\n");
        goto finish;
    }
    initial = exclusive_output(a.output,"initial.csv.tmp");
    final = exclusive_output(a.output,"final.csv.tmp");
    history = exclusive_output(a.output,"relaxation.csv.tmp");
    result = exclusive_output(a.output,"result.json.tmp");
    if (!initial || !final || !history || !result) goto finish;
    if (write_state(initial,&lattice,&a.parameters)) goto finish;
    FKRelaxResult r = {0};
    if (a.evaluate_only) {
        r.evaluations = 1;
        if (fprintf(history,"iteration,energy,projected_max_force,step,evaluations,acceptance\n"
            "0,%.17g,%.17g,0,1,evaluated\n",first.energy.total,first.projected_max_force) < 0)
            goto finish;
    } else {
        (void)phase_relax_lbfgs(&lattice,&a.parameters,&a.relaxation,&r,history,a.target_mean);
        if (r.termination == FK_RELAX_ALLOCATION_FAILED ||
            r.termination == FK_RELAX_INVALID_INPUT ||
            r.termination == FK_RELAX_NONFINITE_STATE ||
            r.termination == FK_RELAX_IO_ERROR) {
            fprintf(stderr,"Equilibrium calculation failed: %s.\n",
                phase_termination_name(r.termination));
            goto finish;
        }
    }
    if (summarize(&lattice,&a.parameters,&last,a.target_mean)) {
        fprintf(stderr,"Final state has nonfinite observables.\n"); goto finish;
    }
    if (write_state(final,&lattice,&a.parameters) ||
        write_result(result,&a,&last,&r,first.energy.total)) goto finish;
    status = a.evaluate_only || r.converged ? 0 : 2;
finish:
    {
        FILE *files[] = {initial,final,history,result};
        for (size_t i = 0; i < sizeof(files)/sizeof(files[0]); ++i)
            if (files[i]) {
                const int failed = ferror(files[i]);
                if (fclose(files[i]) || failed) status = 1;
            }
    }
    if(status==0 || status==2) {
        /* link() refuses to replace a pre-existing destination. Publish the
         * JSON completion record last, after every complete file is closed. */
        const char *names[]={"initial.csv","final.csv","relaxation.csv","result.json"};
        for(size_t k=0;k<sizeof(names)/sizeof(names[0]);++k) {
            const size_t length=strlen(a.output)+strlen(names[k])+7;
            char *temporary=malloc(length), *published=malloc(length);
            if(!temporary || !published) {free(temporary);free(published);status=1;break;}
            (void)snprintf(temporary,length,"%s/%s.tmp",a.output,names[k]);
            (void)snprintf(published,length,"%s/%s",a.output,names[k]);
            if(link(temporary,published) || unlink(temporary)) {
                perror("atomic output publication");status=1;
            }
            free(temporary);free(published);
            if(status==1) break;
        }
    }
    destroy_lattice(&lattice);
    return status;
}
