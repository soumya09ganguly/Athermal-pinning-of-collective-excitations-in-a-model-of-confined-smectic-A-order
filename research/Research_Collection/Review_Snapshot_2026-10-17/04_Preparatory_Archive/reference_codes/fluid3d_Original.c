/*
 * Three-dimensional incompressible Euler fluid on a regular lattice.
 *
 * This is a C/3-D adaptation of 17-fluidSim.html.  It deliberately follows
 * the data-structure style used by Dynamics_Spins_Lattice.c: every lattice
 * site owns a Fields structure and the complete 3-D lattice is one contiguous
 * allocation.  One layer of ghost cells surrounds the physical domain.
 *
 * Build (GCC/Clang):
 *     cc -O2 -std=c11 fluid3d_Original.c -lm -o fluid3d_Original
 * Run:
 *     ./fluid3d_Original [steps] [output_interval]
 *
 * The program writes legacy VTK files that ParaView can open directly.
 */

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define NX 48
#define NY 24
#define NZ 24
#define DENSITY 1000.0
#define DT (1.0 / 60.0)
#define PRESSURE_ITERS 60
#define OVER_RELAXATION 1.9
#define INLET_SPEED 2.0

typedef struct {
    /* Staggered-grid velocities at the negative x/y/z faces of this cell. */
    double u, v, w;
    double new_u, new_v, new_w;
    double pressure;
    double smoke, new_smoke;
    double fluid;                 /* 1.0 = fluid, 0.0 = solid */
} Fields;

typedef struct {
    int lx, ly, lz;               /* dimensions including ghost cells */
    double h;
    Fields *fields;
} Lattice3d;

static double fluid_clamp(double value, double lo, double hi)
{
    return value < lo ? lo : (value > hi ? hi : value);
}

static int geometry3d_is_obstacle(double x, double y, double z,
                                  double width, double height, double depth)
{
    const double cx = 0.35 * width;
    const double cy = 0.50 * height;
    const double cz = 0.50 * depth;
    const double radius = 0.16 * height;
    const double dx = x - cx;
    const double dy = y - cy;
    const double dz = z - cz;
    return dx * dx + dy * dy + dz * dz < radius * radius;
}

static void create_lattice(Lattice3d *lattice, int nx, int ny, int nz,
                           double h);
static void destroy_lattice(Lattice3d *lattice);
static size_t linear_index(const Lattice3d *lattice, int x, int y, int z);
static Fields *get_fields(Lattice3d *lattice, int x, int y, int z);
static const Fields *get_fields_readonly(const Lattice3d *lattice,
                                         int x, int y, int z);
static void setup_wind_tunnel(Lattice3d *lattice);
static void enforce_boundaries(Lattice3d *lattice);
static void integrate(Lattice3d *lattice, double dt, double gravity);
static void solve_incompressibility(Lattice3d *lattice, int iterations,
                                    double dt);
static void extrapolate(Lattice3d *lattice);
static void advect_velocity(Lattice3d *lattice, double dt);
static void advect_smoke(Lattice3d *lattice, double dt);
static void simulate(Lattice3d *lattice, double dt, double gravity,
                     int iterations);
static void write_vtk(const Lattice3d *lattice, int frame);

static void create_lattice(Lattice3d *lattice, int nx, int ny, int nz,
                           double h)
{
    assert(lattice != NULL && nx > 0 && ny > 0 && nz > 0 && h > 0.0);
    lattice->lx = nx + 2;
    lattice->ly = ny + 2;
    lattice->lz = nz + 2;
    lattice->h = h;
    lattice->fields = calloc((size_t)lattice->lx * lattice->ly * lattice->lz,
                             sizeof(*lattice->fields));
    if (lattice->fields == NULL) {
        fprintf(stderr, "Could not allocate the fluid lattice.\n");
        exit(EXIT_FAILURE);
    }
}

static void destroy_lattice(Lattice3d *lattice)
{
    assert(lattice != NULL);
    free(lattice->fields);
    lattice->fields = NULL;
}

static size_t linear_index(const Lattice3d *lattice, int x, int y, int z)
{
    assert(lattice != NULL);
    assert(x >= 0 && x < lattice->lx);
    assert(y >= 0 && y < lattice->ly);
    assert(z >= 0 && z < lattice->lz);
    return ((size_t)x * lattice->ly + (size_t)y) * lattice->lz + (size_t)z;
}

static Fields *get_fields(Lattice3d *lattice, int x, int y, int z)
{
    return &lattice->fields[linear_index(lattice, x, y, z)];
}

static const Fields *get_fields_readonly(const Lattice3d *lattice,
                                         int x, int y, int z)
{
    return &lattice->fields[linear_index(lattice, x, y, z)];
}

static void setup_wind_tunnel(Lattice3d *lattice)
{
    int x, y, z;
    const double width = (lattice->lx - 2) * lattice->h;
    const double height = (lattice->ly - 2) * lattice->h;
    const double depth = (lattice->lz - 2) * lattice->h;
    const double cy = 0.50 * (lattice->ly - 2) * lattice->h;
    const double cz = 0.50 * (lattice->lz - 2) * lattice->h;

    for (x = 0; x < lattice->lx; ++x) {
        for (y = 0; y < lattice->ly; ++y) {
            for (z = 0; z < lattice->lz; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                double px = (x - 0.5) * lattice->h;
                double py = (y - 0.5) * lattice->h;
                double pz = (z - 0.5) * lattice->h;
                int wall = x == 0 || y == 0 || y == lattice->ly - 1 ||
                           z == 0 || z == lattice->lz - 1;
                int obstacle = geometry3d_is_obstacle(px, py, pz, width,
                                                      height, depth);

                f->fluid = (wall || obstacle) ? 0.0 : 1.0;
                f->smoke = 1.0;
                f->u = 0.0;
            }
        }
    }

    /* A circular dark-smoke nozzle on the inlet plane. */
    for (y = 1; y < lattice->ly - 1; ++y) {
        for (z = 1; z < lattice->lz - 1; ++z) {
            get_fields(lattice, 1, y, z)->u = INLET_SPEED;
            double py = (y - 0.5) * lattice->h - cy;
            double pz = (z - 0.5) * lattice->h - cz;
            if (py * py + pz * pz < 0.10 * 0.10) {
                get_fields(lattice, 1, y, z)->smoke = 0.0;
            }
        }
    }
    enforce_boundaries(lattice);
}

static void refresh_inlet(Lattice3d *lattice)
{
    int y, z;
    double cy = 0.50 * (lattice->ly - 2) * lattice->h;
    double cz = 0.50 * (lattice->lz - 2) * lattice->h;
    for (y = 1; y < lattice->ly - 1; ++y) {
        for (z = 1; z < lattice->lz - 1; ++z) {
            Fields *f = get_fields(lattice, 1, y, z);
            double py = (y - 0.5) * lattice->h - cy;
            double pz = (z - 0.5) * lattice->h - cz;
            f->u = INLET_SPEED;
            f->smoke = py * py + pz * pz < 0.01 ? 0.0 : 1.0;
        }
    }
}

/*
 * A velocity component lives on a cell face.  A solid cell therefore fixes
 * both faces normal to each coordinate direction, not merely the values held
 * by the solid cell itself.  This is the no-penetration condition that makes
 * the flow divert around the spherical obstacle and the tunnel walls.
 */
static void enforce_boundaries(Lattice3d *lattice)
{
    int x, y, z;
    for (x = 0; x < lattice->lx; ++x) {
        for (y = 0; y < lattice->ly; ++y) {
            for (z = 0; z < lattice->lz; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                if (f->fluid != 0.0)
                    continue;
                f->u = f->v = f->w = 0.0;
                /* x == 0 is the prescribed inflow boundary, not a rigid wall. */
                if (x > 0 && x + 1 < lattice->lx)
                    get_fields(lattice, x + 1, y, z)->u = 0.0;
                if (y + 1 < lattice->ly)
                    get_fields(lattice, x, y + 1, z)->v = 0.0;
                if (z + 1 < lattice->lz)
                    get_fields(lattice, x, y, z + 1)->w = 0.0;
            }
        }
    }
}

static void integrate(Lattice3d *lattice, double dt, double gravity)
{
    int x, y, z;
    for (x = 1; x < lattice->lx - 1; ++x)
        for (y = 1; y < lattice->ly - 1; ++y)
            for (z = 1; z < lattice->lz - 1; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                const Fields *below = get_fields_readonly(lattice, x, y - 1, z);
                if (f->fluid != 0.0 && below->fluid != 0.0)
                    f->v += gravity * dt;
            }
}

static void solve_incompressibility(Lattice3d *lattice, int iterations,
                                    double dt)
{
    int iter, x, y, z;
    double cp = DENSITY * lattice->h / dt;

    for (x = 0; x < lattice->lx; ++x)
        for (y = 0; y < lattice->ly; ++y)
            for (z = 0; z < lattice->lz; ++z)
                get_fields(lattice, x, y, z)->pressure = 0.0;

    for (iter = 0; iter < iterations; ++iter) {
        for (x = 1; x < lattice->lx - 1; ++x) {
            for (y = 1; y < lattice->ly - 1; ++y) {
                for (z = 1; z < lattice->lz - 1; ++z) {
                    Fields *c = get_fields(lattice, x, y, z);
                    Fields *xm = get_fields(lattice, x - 1, y, z);
                    Fields *xp = get_fields(lattice, x + 1, y, z);
                    Fields *ym = get_fields(lattice, x, y - 1, z);
                    Fields *yp = get_fields(lattice, x, y + 1, z);
                    Fields *zm = get_fields(lattice, x, y, z - 1);
                    Fields *zp = get_fields(lattice, x, y, z + 1);
                    double sum, div, correction;

                    if (c->fluid == 0.0)
                        continue;
                    sum = xm->fluid + xp->fluid + ym->fluid + yp->fluid +
                          zm->fluid + zp->fluid;
                    if (sum == 0.0)
                        continue;

                    div = xp->u - c->u + yp->v - c->v + zp->w - c->w;
                    correction = -OVER_RELAXATION * div / sum;
                    c->pressure += cp * correction;
                    c->u  -= xm->fluid * correction;
                    xp->u += xp->fluid * correction;
                    c->v  -= ym->fluid * correction;
                    yp->v += yp->fluid * correction;
                    c->w  -= zm->fluid * correction;
                    zp->w += zp->fluid * correction;
                }
            }
        }
    }
}

static void extrapolate(Lattice3d *lattice)
{
    int x, y, z;
    for (x = 0; x < lattice->lx; ++x)
        for (z = 0; z < lattice->lz; ++z) {
            get_fields(lattice, x, 0, z)->u = get_fields(lattice, x, 1, z)->u;
            get_fields(lattice, x, lattice->ly - 1, z)->u =
                get_fields(lattice, x, lattice->ly - 2, z)->u;
            get_fields(lattice, x, 0, z)->w = get_fields(lattice, x, 1, z)->w;
            get_fields(lattice, x, lattice->ly - 1, z)->w =
                get_fields(lattice, x, lattice->ly - 2, z)->w;
        }
    for (y = 0; y < lattice->ly; ++y)
        for (z = 0; z < lattice->lz; ++z) {
            get_fields(lattice, 0, y, z)->v = get_fields(lattice, 1, y, z)->v;
            get_fields(lattice, lattice->lx - 1, y, z)->v =
                get_fields(lattice, lattice->lx - 2, y, z)->v;
            get_fields(lattice, 0, y, z)->w = get_fields(lattice, 1, y, z)->w;
            get_fields(lattice, lattice->lx - 1, y, z)->w =
                get_fields(lattice, lattice->lx - 2, y, z)->w;
        }
    for (x = 0; x < lattice->lx; ++x)
        for (y = 0; y < lattice->ly; ++y) {
            get_fields(lattice, x, y, 0)->u = get_fields(lattice, x, y, 1)->u;
            get_fields(lattice, x, y, lattice->lz - 1)->u =
                get_fields(lattice, x, y, lattice->lz - 2)->u;
            get_fields(lattice, x, y, 0)->v = get_fields(lattice, x, y, 1)->v;
            get_fields(lattice, x, y, lattice->lz - 1)->v =
                get_fields(lattice, x, y, lattice->lz - 2)->v;
        }
}

/* Trilinear sampling.  Offsets locate cell-centred or staggered quantities. */
static double sample_field(const Lattice3d *l, double x, double y, double z,
                           int field)
{
    double ox = 0.5, oy = 0.5, oz = 0.5;
    double gx, gy, gz, tx, ty, tz, value = 0.0;
    int x0, y0, z0, dx, dy, dz;
    if (field == 0) ox = 0.0;       /* u */
    if (field == 1) oy = 0.0;       /* v */
    if (field == 2) oz = 0.0;       /* w */

    gx = fluid_clamp(x / l->h - ox, 0.0, l->lx - 1.001);
    gy = fluid_clamp(y / l->h - oy, 0.0, l->ly - 1.001);
    gz = fluid_clamp(z / l->h - oz, 0.0, l->lz - 1.001);
    x0 = (int)floor(gx); y0 = (int)floor(gy); z0 = (int)floor(gz);
    tx = gx - x0; ty = gy - y0; tz = gz - z0;

    for (dx = 0; dx <= 1; ++dx)
        for (dy = 0; dy <= 1; ++dy)
            for (dz = 0; dz <= 1; ++dz) {
                const Fields *f = get_fields_readonly(l, x0 + dx, y0 + dy, z0 + dz);
                double q = field == 0 ? f->u : field == 1 ? f->v :
                           field == 2 ? f->w : f->smoke;
                double wx = dx ? tx : 1.0 - tx;
                double wy = dy ? ty : 1.0 - ty;
                double wz = dz ? tz : 1.0 - tz;
                value += wx * wy * wz * q;
            }
    return value;
}

static void velocity_at(const Lattice3d *l, double x, double y, double z,
                        double *u, double *v, double *w)
{
    *u = sample_field(l, x, y, z, 0);
    *v = sample_field(l, x, y, z, 1);
    *w = sample_field(l, x, y, z, 2);
}

static void advect_velocity(Lattice3d *lattice, double dt)
{
    int x, y, z;
    double h = lattice->h;
    for (x = 0; x < lattice->lx; ++x)
        for (y = 0; y < lattice->ly; ++y)
            for (z = 0; z < lattice->lz; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                f->new_u = f->u; f->new_v = f->v; f->new_w = f->w;
            }

    for (x = 1; x < lattice->lx - 1; ++x)
        for (y = 1; y < lattice->ly - 1; ++y)
            for (z = 1; z < lattice->lz - 1; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                double px, py, pz, u, v, w;
                if (f->fluid == 0.0) continue;

                px = x*h; py = (y+0.5)*h; pz = (z+0.5)*h;
                velocity_at(lattice, px, py, pz, &u, &v, &w);
                f->new_u = sample_field(lattice, px-dt*u, py-dt*v, pz-dt*w, 0);

                px = (x+0.5)*h; py = y*h; pz = (z+0.5)*h;
                velocity_at(lattice, px, py, pz, &u, &v, &w);
                f->new_v = sample_field(lattice, px-dt*u, py-dt*v, pz-dt*w, 1);

                px = (x+0.5)*h; py = (y+0.5)*h; pz = z*h;
                velocity_at(lattice, px, py, pz, &u, &v, &w);
                f->new_w = sample_field(lattice, px-dt*u, py-dt*v, pz-dt*w, 2);
            }

    for (x = 0; x < lattice->lx; ++x)
        for (y = 0; y < lattice->ly; ++y)
            for (z = 0; z < lattice->lz; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                f->u = f->new_u; f->v = f->new_v; f->w = f->new_w;
            }
}

static void advect_smoke(Lattice3d *lattice, double dt)
{
    int x, y, z;
    double h = lattice->h;
    for (x = 0; x < lattice->lx; ++x)
        for (y = 0; y < lattice->ly; ++y)
            for (z = 0; z < lattice->lz; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                f->new_smoke = f->smoke;
            }

    for (x = 1; x < lattice->lx - 1; ++x)
        for (y = 1; y < lattice->ly - 1; ++y)
            for (z = 1; z < lattice->lz - 1; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                double px = (x+0.5)*h, py = (y+0.5)*h, pz = (z+0.5)*h;
                double u, v, w;
                if (f->fluid == 0.0) continue;
                velocity_at(lattice, px, py, pz, &u, &v, &w);
                f->new_smoke = sample_field(lattice, px-dt*u, py-dt*v,
                                            pz-dt*w, 3);
            }
    for (x = 0; x < lattice->lx; ++x)
        for (y = 0; y < lattice->ly; ++y)
            for (z = 0; z < lattice->lz; ++z) {
                Fields *f = get_fields(lattice, x, y, z);
                f->smoke = f->new_smoke;
            }
}

static void simulate(Lattice3d *lattice, double dt, double gravity,
                     int iterations)
{
    refresh_inlet(lattice);
    enforce_boundaries(lattice);
    integrate(lattice, dt, gravity);
    solve_incompressibility(lattice, iterations, dt);
    refresh_inlet(lattice);
    enforce_boundaries(lattice);
    extrapolate(lattice);
    advect_velocity(lattice, dt);
    refresh_inlet(lattice);
    enforce_boundaries(lattice);
    advect_smoke(lattice, dt);
}

static void write_vtk(const Lattice3d *lattice, int frame)
{
    char filename[80];
    FILE *fp;
    int x, y, z;
    int nx = lattice->lx - 2, ny = lattice->ly - 2, nz = lattice->lz - 2;
    long count = (long)nx * ny * nz;
    snprintf(filename, sizeof filename, "fluid3d_%05d.vtk", frame);
    fp = fopen(filename, "w");
    if (!fp) { perror(filename); exit(EXIT_FAILURE); }

    fprintf(fp, "# vtk DataFile Version 3.0\n3-D Euler fluid\nASCII\n");
    fprintf(fp, "DATASET STRUCTURED_POINTS\nDIMENSIONS %d %d %d\n", nx, ny, nz);
    fprintf(fp, "ORIGIN 0 0 0\nSPACING %.9g %.9g %.9g\n", lattice->h,
            lattice->h, lattice->h);
    fprintf(fp, "POINT_DATA %ld\nSCALARS smoke double 1\nLOOKUP_TABLE default\n", count);
    for (z = 1; z <= nz; ++z)
        for (y = 1; y <= ny; ++y)
            for (x = 1; x <= nx; ++x)
                fprintf(fp, "%.9g\n", get_fields_readonly(lattice,x,y,z)->smoke);
    /* ParaView volume rendering expects zero-valued empty space. */
    fprintf(fp, "SCALARS smoke_density double 1\nLOOKUP_TABLE default\n");
    for (z = 1; z <= nz; ++z)
        for (y = 1; y <= ny; ++y)
            for (x = 1; x <= nx; ++x) {
                double density = 1.0 - get_fields_readonly(lattice,x,y,z)->smoke;
                fprintf(fp, "%.9g\n", fluid_clamp(density, 0.0, 1.0));
            }
    fprintf(fp, "SCALARS pressure double 1\nLOOKUP_TABLE default\n");
    for (z = 1; z <= nz; ++z)
        for (y = 1; y <= ny; ++y)
            for (x = 1; x <= nx; ++x)
                fprintf(fp, "%.9g\n", get_fields_readonly(lattice,x,y,z)->pressure);
    fprintf(fp, "SCALARS solid int 1\nLOOKUP_TABLE default\n");
    for (z = 1; z <= nz; ++z)
        for (y = 1; y <= ny; ++y)
            for (x = 1; x <= nx; ++x)
                fprintf(fp, "%d\n", get_fields_readonly(lattice,x,y,z)->fluid == 0.0);
    fprintf(fp, "SCALARS speed double 1\nLOOKUP_TABLE default\n");
    for (z = 1; z <= nz; ++z)
        for (y = 1; y <= ny; ++y)
            for (x = 1; x <= nx; ++x) {
                const Fields *f = get_fields_readonly(lattice,x,y,z);
                const Fields *xp = get_fields_readonly(lattice,x+1,y,z);
                const Fields *yp = get_fields_readonly(lattice,x,y+1,z);
                const Fields *zp = get_fields_readonly(lattice,x,y,z+1);
                double u = 0.5*(f->u+xp->u);
                double v = 0.5*(f->v+yp->v);
                double w = 0.5*(f->w+zp->w);
                fprintf(fp, "%.9g\n", sqrt(u*u + v*v + w*w));
            }
    fprintf(fp, "VECTORS velocity double\n");
    for (z = 1; z <= nz; ++z)
        for (y = 1; y <= ny; ++y)
            for (x = 1; x <= nx; ++x) {
                const Fields *f = get_fields_readonly(lattice,x,y,z);
                const Fields *xp = get_fields_readonly(lattice,x+1,y,z);
                const Fields *yp = get_fields_readonly(lattice,x,y+1,z);
                const Fields *zp = get_fields_readonly(lattice,x,y,z+1);
                fprintf(fp, "%.9g %.9g %.9g\n", 0.5*(f->u+xp->u),
                        0.5*(f->v+yp->v), 0.5*(f->w+zp->w));
            }
    fclose(fp);
    printf("Wrote %s\n", filename);
}

int main(int argc, char **argv)
{
    Lattice3d lattice;
    int step, steps = 300, output_interval = 30;
    double h = 1.0 / NY;
    if (argc > 1) steps = atoi(argv[1]);
    if (argc > 2) output_interval = atoi(argv[2]);
    if (steps < 0 || output_interval <= 0) {
        fprintf(stderr, "Usage: %s [nonnegative_steps] [positive_output_interval]\n",
                argv[0]);
        return EXIT_FAILURE;
    }

    create_lattice(&lattice, NX, NY, NZ, h);
    setup_wind_tunnel(&lattice);
    write_vtk(&lattice, 0);
    for (step = 1; step <= steps; ++step) {
        simulate(&lattice, DT, 0.0, PRESSURE_ITERS);
        if (step % output_interval == 0 || step == steps)
            write_vtk(&lattice, step);
    }
    destroy_lattice(&lattice);
    return EXIT_SUCCESS;
}
