#define _POSIX_C_SOURCE 200809L
#include "fk.h"

#include <dirent.h>
#include <errno.h>
#include <fcntl.h>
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
 * not a certificate of stability or global optimality. */
typedef struct {
    size_t n;
    long j, periods;
    FKParameters parameters;
    FKRelaxOptions relaxation;
    const char *input, *output;
    int evaluate_only;
} Arguments;

typedef struct {
    FKEnergy energy;
    double max_force, rms_force, min_bond, max_bond, winding_error;
} Summary;

static const double pi = 3.141592653589793238462643383279502884;

static void usage(FILE *stream, const char *program) {
    fprintf(stream,
        "Usage: %s --n N --j J --g G --input FILE --output EMPTY_DIRECTORY\n"
        "       [--delta D] [--tolerance T] [--max-iterations I] [--history H]\n"
        "       [--evaluate-only]\n"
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
           EVALUATE, OPTION_COUNT };
    static const char *names[OPTION_COUNT] = {
        "--n", "--j", "--g", "--delta", "--input", "--output", "--tolerance",
        "--max-iterations", "--history", "--evaluate-only"
    };
    unsigned seen = 0;
    *a = (Arguments){0,0,0,{0.0,0.0},{20000,12,1e-10},NULL,NULL,0};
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
    const unsigned required = (1u<<N)|(1u<<J)|(1u<<G)|(1u<<INPUT)|(1u<<OUTPUT);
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

static int summarize(Lattice1d *lattice, const FKParameters *p, Summary *s) {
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
    return isfinite(s->rms_force) && isfinite(s->winding_error) ? 0 : -1;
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
        relax_termination_name(r->termination);
    const int converged = a->evaluate_only ?
        s->max_force <= a->relaxation.force_tolerance : r->converged;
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
        "  \"max_bond\": %.17g,\n  \"winding_error\": %.17g\n}\n",
        a->n,a->periods,a->j,a->parameters.g,a->parameters.delta,
        a->evaluate_only ? "true" : "false",a->relaxation.force_tolerance,
        a->relaxation.max_iterations,a->relaxation.history,
        converged ? "true" : "false",termination,r->iterations,r->evaluations,
        s->max_force,s->rms_force,initial_energy,s->energy.total,s->energy.spring,
        s->energy.substrate,s->energy.reference_relative,s->min_bond,s->max_bond,
        s->winding_error) < 0 ? -1 : 0;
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
    Summary first, last;
    if (summarize(&lattice,&a.parameters,&first)) {
        fprintf(stderr,"Initial state has nonfinite energy, force, or geometry.\n");
        goto finish;
    }
    initial = exclusive_output(a.output,"initial.csv");
    final = exclusive_output(a.output,"final.csv");
    history = exclusive_output(a.output,"relaxation.csv");
    result = exclusive_output(a.output,"result.json");
    if (!initial || !final || !history || !result) goto finish;
    if (write_state(initial,&lattice,&a.parameters)) goto finish;
    FKRelaxResult r = {0};
    if (a.evaluate_only) {
        r.evaluations = 1;
        if (fprintf(history,"iteration,energy,max_force,step,evaluations,acceptance\n"
            "0,%.17g,%.17g,0,1,evaluated\n",first.energy.total,first.max_force) < 0)
            goto finish;
    } else {
        (void)relax_lbfgs(&lattice,&a.parameters,&a.relaxation,&r,history);
        if (r.termination == FK_RELAX_ALLOCATION_FAILED ||
            r.termination == FK_RELAX_INVALID_INPUT ||
            r.termination == FK_RELAX_NONFINITE_STATE ||
            r.termination == FK_RELAX_IO_ERROR) {
            fprintf(stderr,"Equilibrium calculation failed: %s.\n",
                relax_termination_name(r.termination));
            goto finish;
        }
    }
    if (summarize(&lattice,&a.parameters,&last)) {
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
    destroy_lattice(&lattice);
    return status;
}
