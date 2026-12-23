#define _POSIX_C_SOURCE 200809L
#include "fk.h"

#include <ctype.h>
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

/* Conservative, equal-mass FK dynamics. All integration stages use the same
 * full-chain force implementation as the validated equilibrium model. The
 * output is an actual trajectory, not an imposed normal-mode animation.
 * trajectory.bin contains frame-major [u_0,v_0,...,u_(N-1),v_(N-1)] doubles;
 * result.json specifies the native binary64 byte order and sampling schedule.
 */
typedef struct {
    size_t n, steps, save_every;
    long j, periods;
    FKParameters parameters;
    double dt;
    const char *input, *output, *method;
} Arguments;

typedef struct {
    long double kinetic, potential, total;
    double max_force;
} Summary;

static const double pi = 3.141592653589793238462643383279502884;

static void usage(FILE *stream, const char *program) {
    fprintf(stream,
        "Usage: %s --n N --j J --g G --dt DT --steps STEPS\n"
        "       --save-every STRIDE --method rk4|verlet --input FILE\n"
        "       --output EMPTY_DIRECTORY [--delta D]\n"
        "Input: CSV header index,u,v, followed by exactly N finite ordered rows.\n"
        "Defaults: delta=0. STEPS and STRIDE must be positive, and STEPS must\n"
        "be divisible by STRIDE. Initial and final frames are always saved.\n"
        "Units: b, K*b*b, sqrt(m/K); equal masses; twisted boundary u[n]=u[0]+j.\n"
        "Outputs: trajectory.bin, diagnostics.csv, result.json; no overwrites.\n"
        "Exit: 0 success; 1 invalid input, I/O, allocation, or nonfinite dynamics.\n",
        program);
}

static int no_space(const char *text) {
    if (!text || !*text) return 0;
    for (const unsigned char *p=(const unsigned char *)text; *p; ++p)
        if (isspace(*p)) return 0;
    return 1;
}

static int parse_size(const char *text, size_t *answer) {
    if (!text || !*text) return -1;
    for (const char *p=text; *p; ++p) if (*p<'0' || *p>'9') return -1;
    errno=0;
    char *end=NULL;
    const uintmax_t value=strtoumax(text,&end,10);
    if (errno || !end || *end || value>SIZE_MAX) return -1;
    *answer=(size_t)value;
    return 0;
}

static int parse_long(const char *text, long *answer) {
    if (!text || !*text) return -1;
    const char *p=text;
    if (*p=='+' || *p=='-') ++p;
    if (!*p) return -1;
    for (; *p; ++p) if (*p<'0' || *p>'9') return -1;
    errno=0;
    char *end=NULL;
    const long value=strtol(text,&end,10);
    if (errno || !end || *end) return -1;
    *answer=value;
    return 0;
}

static int parse_double(const char *text, double *answer) {
    if (!no_space(text)) return -1;
    errno=0;
    char *end=NULL;
    const double value=strtod(text,&end);
    if (errno || !end || end==text || *end || !isfinite(value)) return -1;
    *answer=value;
    return 0;
}

static int arguments(int argc, char **argv, Arguments *a) {
    enum { N,J,G,DELTA,DT,STEPS,STRIDE,METHOD,INPUT,OUTPUT,OPTION_COUNT };
    static const char *names[OPTION_COUNT]={
        "--n","--j","--g","--delta","--dt","--steps","--save-every",
        "--method","--input","--output"
    };
    unsigned seen=0;
    *a=(Arguments){0};
    for (int i=1; i<argc; ++i) {
        int key=-1;
        for (int k=0; k<OPTION_COUNT; ++k)
            if (strcmp(argv[i],names[k])==0) { key=k; break; }
        if (key<0 || (seen&(1u<<key))) {
            fprintf(stderr,"Unknown or repeated option: %s\n",argv[i]);
            return -1;
        }
        seen|=1u<<key;
        if (++i==argc) { fprintf(stderr,"Missing option value.\n"); return -1; }
        int invalid=0;
        switch (key) {
            case N: invalid=parse_size(argv[i],&a->n); break;
            case J: invalid=parse_long(argv[i],&a->j); break;
            case G: invalid=parse_double(argv[i],&a->parameters.g); break;
            case DELTA: invalid=parse_double(argv[i],&a->parameters.delta); break;
            case DT: invalid=parse_double(argv[i],&a->dt); break;
            case STEPS: invalid=parse_size(argv[i],&a->steps); break;
            case STRIDE: invalid=parse_size(argv[i],&a->save_every); break;
            case METHOD: a->method=argv[i]; break;
            case INPUT: a->input=argv[i]; break;
            case OUTPUT: a->output=argv[i]; break;
        }
        if (invalid) { fprintf(stderr,"Invalid value for %s.\n",names[key]); return -1; }
    }
    const unsigned required=((1u<<OPTION_COUNT)-1u)&~(1u<<DELTA);
    if ((seen&required)!=required || a->n<2 || a->n>(size_t)LONG_MAX ||
        a->n>SIZE_MAX/sizeof(Fields) || a->n>SIZE_MAX/(2*sizeof(double)) ||
        a->parameters.g<0.0 || a->dt<=0.0 || a->steps==0 ||
        a->steps==SIZE_MAX || a->save_every==0 ||
        a->steps%a->save_every!=0 ||
        !isfinite(a->dt*(double)a->steps) ||
        (strcmp(a->method,"rk4") && strcmp(a->method,"verlet")) ||
        (a->j>0 && (long)a->n>LONG_MAX-a->j)) {
        fprintf(stderr,"Missing required options or out-of-range parameters.\n");
        return -1;
    }
    a->periods=(long)a->n+a->j;
    if (a->periods<=0 ||
        a->steps/a->save_every+1>SIZE_MAX/(2*a->n*sizeof(double))) {
        fprintf(stderr,"M=N+j must be positive and trajectory byte count representable.\n");
        return -1;
    }
    return 0;
}

static void strip_eol(char *line) {
    const size_t n=strlen(line);
    if (n && line[n-1]=='\n') line[n-1]='\0';
    const size_t m=strlen(line);
    if (m && line[m-1]=='\r') line[m-1]='\0';
}

static int load_input(const char *path, Lattice1d *lattice) {
    FILE *file=fopen(path,"r");
    if (!file) { perror(path); return -1; }
    char *line=NULL;
    size_t capacity=0;
    int status=-1;
    ssize_t length=getline(&line,&capacity,file);
    if (length<0 || memchr(line,'\0',(size_t)length)) goto finish;
    strip_eol(line);
    if (strcmp(line,"index,u,v")!=0) goto finish;
    for (size_t i=0; i<lattice->n; ++i) {
        length=getline(&line,&capacity,file);
        if (length<0 || memchr(line,'\0',(size_t)length)) goto finish;
        strip_eol(line);
        char *first=strchr(line,',');
        if (!first) goto finish;
        char *second=strchr(first+1,',');
        if (!second || strchr(second+1,',')) goto finish;
        *first='\0'; *second='\0';
        size_t index;
        double u,v;
        if (parse_size(line,&index) || index!=i ||
            parse_double(first+1,&u) || parse_double(second+1,&v)) goto finish;
        lattice->fields[i].u=u;
        lattice->fields[i].v=v;
    }
    if (getline(&line,&capacity,file)>=0 || ferror(file)) goto finish;
    status=0;
finish:
    free(line);
    if (fclose(file)) status=-1;
    if (status) fprintf(stderr,"Invalid input CSV: expected index,u,v and exactly %zu finite ordered rows.\n",lattice->n);
    return status;
}

static int empty_directory(const char *path) {
    DIR *directory=opendir(path);
    if (!directory) { perror(path); return -1; }
    errno=0;
    struct dirent *entry;
    int status=0;
    while ((entry=readdir(directory))) {
        if (strcmp(entry->d_name,".") && strcmp(entry->d_name,"..")) {
            fprintf(stderr,"Output directory must be empty: %s\n",path);
            status=-1;
            break;
        }
    }
    if (!entry && errno) status=-1;
    if (closedir(directory)) status=-1;
    return status;
}

static FILE *exclusive_output(const char *directory, const char *name,
                              const char *mode) {
    const size_t a=strlen(directory),b=strlen(name);
    if (a>SIZE_MAX-b-2) { errno=ENAMETOOLONG; return NULL; }
    char *path=malloc(a+b+2);
    if (!path) return NULL;
    (void)snprintf(path,a+b+2,"%s/%s",directory,name);
    const int descriptor=open(path,O_WRONLY|O_CREAT|O_EXCL,0666);
    if (descriptor<0) { perror(path); free(path); return NULL; }
    FILE *file=fdopen(descriptor,mode);
    if (!file) { perror(path); (void)close(descriptor); }
    free(path);
    return file;
}

static int summarize(Lattice1d *lattice, const FKParameters *p, Summary *s) {
    *s=(Summary){0};
    compute_forces(lattice,p);
    for (size_t i=0; i<lattice->n; ++i) {
        const double u=lattice->fields[i].u;
        const double v=lattice->fields[i].v;
        const double next=i+1<lattice->n ? lattice->fields[i+1].u :
            lattice->fields[0].u+(double)winding_charge(lattice);
        const double force=lattice->fields[i].force;
        if (!isfinite(u) || !isfinite(v) || !isfinite(next) || !isfinite(force))
            return -1;
        const long double extension=(long double)next-u-(long double)p->delta;
        const double sine=sin(pi*remainder(u,1.0));
        s->kinetic+=0.5L*(long double)v*v;
        s->potential+=0.5L*extension*extension+
            2.0L*(long double)p->g*sine*sine;
        s->max_force=fmax(s->max_force,fabs(force));
    }
    s->total=s->kinetic+s->potential;
    return isfinite(s->kinetic) && isfinite(s->potential) && isfinite(s->total) ? 0 : -1;
}

static int finite_step(const Lattice1d *lattice) {
    for (size_t i=0; i<lattice->n; ++i)
        if (!isfinite(lattice->fields[i].u) ||
            !isfinite(lattice->fields[i].v) ||
            !isfinite(lattice->fields[i].force)) return -1;
    return 0;
}

static int write_frame(FILE *binary,FILE *diagnostics,const Lattice1d *lattice,
                       const Summary *s,double *buffer,double time) {
    for (size_t i=0; i<lattice->n; ++i) {
        buffer[2*i]=lattice->fields[i].u;
        buffer[2*i+1]=lattice->fields[i].v;
    }
    if (fwrite(buffer,sizeof(double),2*lattice->n,binary)!=2*lattice->n ||
        fprintf(diagnostics,"%.17g,%.21Lg,%.21Lg,%.21Lg,%.17g\n",
            time,s->kinetic,s->potential,s->total,s->max_force)<0) return -1;
    return 0;
}

static int write_result(FILE *file,const Arguments *a,size_t completed,
                        size_t frames,int success) {
    const uint16_t probe=1;
    const char *endian=*(const unsigned char *)&probe ? "little" : "big";
    return fprintf(file,
        "{\n  \"schema\": \"fk-dynamics-v1\",\n  \"success\": %s,\n"
        "  \"n\": %zu,\n  \"j\": %ld,\n  \"periods\": %ld,\n"
        "  \"g\": %.17g,\n  \"delta\": %.17g,\n"
        "  \"method\": \"%s\",\n  \"dt\": %.17g,\n"
        "  \"requested_steps\": %zu,\n  \"completed_steps\": %zu,\n"
        "  \"save_every\": %zu,\n  \"frames\": %zu,\n"
        "  \"sample_interval\": %.17g,\n  \"final_time\": %.17g,\n"
        "  \"trajectory\": {\"file\": \"trajectory.bin\","
        " \"dtype\": \"float64\", \"byte_order\": \"%s\","
        " \"shape\": [%zu, %zu, 2], \"order\": \"C\","
        " \"columns\": [\"u\", \"v\"], \"header_bytes\": 0},\n"
        "  \"units\": {\"length\": \"b\", \"time\": \"sqrt(m/K)\","
        " \"energy\": \"K*b*b\", \"mass\": \"m\"},\n"
        "  \"boundary\": \"u[n]=u[0]+j; v[n]=v[0]\",\n"
        "  \"diagnostic_energy\": \"long double sum; 21 significant decimal digits\"\n}\n",
        success ? "true" : "false",a->n,a->j,a->periods,
        a->parameters.g,a->parameters.delta,a->method,a->dt,
        a->steps,completed,a->save_every,frames,a->dt*(double)a->save_every,
        a->dt*(double)completed,endian,frames,a->n)<0 ? -1 : 0;
}

int main(int argc,char **argv) {
    if (argc==2 && strcmp(argv[1],"--help")==0) { usage(stdout,argv[0]); return 0; }
    Arguments a;
    if (arguments(argc,argv,&a)) { usage(stderr,argv[0]); return 1; }
    if (CHAR_BIT!=8 || sizeof(double)!=8 || DBL_MANT_DIG!=53 || DBL_MAX_EXP!=1024) {
        fprintf(stderr,"This trajectory format requires IEEE binary64 doubles.\n");
        return 1;
    }
    Lattice1d lattice={0};
    RK4Workspace workspace={0};
    FILE *binary=NULL,*diagnostics=NULL,*result=NULL;
    double *buffer=NULL;
    size_t completed=0,frames=0;
    int status=1;
    const int use_rk4=strcmp(a.method,"rk4")==0;
    if (empty_directory(a.output) || create_lattice(&lattice,a.n,a.periods) ||
        load_input(a.input,&lattice)) goto finish;
    Summary summary;
    if (summarize(&lattice,&a.parameters,&summary)) {
        fprintf(stderr,"Initial energy or force is nonfinite.\n");
        goto finish;
    }
    if (use_rk4 && create_rk4_workspace(&lattice,&workspace)) goto finish;
    buffer=malloc(2*a.n*sizeof(*buffer));
    if (!buffer) goto finish;
    binary=exclusive_output(a.output,"trajectory.bin","wb");
    diagnostics=exclusive_output(a.output,"diagnostics.csv","w");
    result=exclusive_output(a.output,"result.json","w");
    if (!binary || !diagnostics || !result) goto finish;
    if (fprintf(diagnostics,"time,kinetic,potential,total,max_abs_force\n")<0 ||
        write_frame(binary,diagnostics,&lattice,&summary,buffer,0.0)) goto finish;
    frames=1;
    for (size_t step=1; step<=a.steps; ++step) {
        const int failed=use_rk4 ? rk4_step(&lattice,&a.parameters,&workspace,a.dt) :
            verlet_step(&lattice,&a.parameters,a.dt);
        if (failed || finite_step(&lattice)) {
            fprintf(stderr,"Nonfinite dynamics or integrator failure at step %zu.\n",step);
            goto finish;
        }
        completed=step;
        if (step%a.save_every==0) {
            if (summarize(&lattice,&a.parameters,&summary) ||
                write_frame(binary,diagnostics,&lattice,&summary,buffer,a.dt*(double)step))
                goto finish;
            ++frames;
        }
    }
    status=0;
finish:
    /* Close data before publishing success so disk-full and flush failures
     * cannot leave a successful metadata record for truncated trajectories. */
    if (binary && fclose(binary)) status=1;
    if (diagnostics && fclose(diagnostics)) status=1;
    if (result) {
        if (write_result(result,&a,completed,frames,status==0)) status=1;
        if (fclose(result)) status=1;
    }
    free(buffer);
    destroy_rk4_workspace(&workspace);
    destroy_lattice(&lattice);
    if (status) fprintf(stderr,"Dynamics did not complete successfully.\n");
    return status;
}
