#include "fk.h"

#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double pi = 3.141592653589793238462643383279502884;
static FILE *checks;
static const char *output_directory;
static int failed_checks, io_failure;
static void initialize_nontrivial(Lattice1d *lattice);

static FILE *open_output(const char *name) {
    char path[4096];
    int count = snprintf(path, sizeof path, "%s/%s", output_directory, name);
    if (count < 0 || (size_t)count >= sizeof path) {
        fprintf(stderr, "Output path is too long: %s\n", name);
        io_failure = 1;
        return NULL;
    }
    FILE *file = fopen(path, "w");
    if (!file) { perror(path); io_failure = 1; }
    return file;
}

static void close_output(FILE *file) {
    if (!file) return;
    const int write_error = ferror(file);
    const int close_error = fclose(file);
    if (write_error || close_error != 0) {
        fprintf(stderr, "An output stream could not be written or closed.\n");
        io_failure = 1;
    }
}

static void check_limit(const char *name, double metric, double limit) {
    const int passed = isfinite(metric) && metric <= limit;
    fprintf(checks, "%s,%.17g,%.17g,%d\n", name, metric, limit, passed);
    printf("%s %-46s metric %.6g (limit %.6g)\n",
           passed ? "PASS" : "FAIL", name, metric, limit);
    if (!passed) failed_checks++;
}

/* fmax(a,NaN) returns a in C: a failed calculation must instead fail a
 * validation reduction. Once nonfinite, an error remains nonfinite. */
static double max_error_finite(double previous, double error) {
    return isfinite(previous) && isfinite(error) ? fmax(previous,error) : INFINITY;
}

static int same_uv(const Lattice1d *chain, const Fields *saved) {
    for (size_t i = 0; i < chain->n; ++i)
        if (memcmp(&chain->fields[i].u,&saved[i].u,sizeof(double)) != 0 ||
            memcmp(&chain->fields[i].v,&saved[i].v,sizeof(double)) != 0) return 0;
    return 1;
}

static int cleared_result(const FKRelaxResult *result) {
    return result->converged == 0 && result->iterations == 0 &&
        result->evaluations == 0 && result->max_force == 0.0 &&
        result->initial_energy == 0.0 && result->final_energy == 0.0;
}

static int rejects_relax(Lattice1d *chain, const FKParameters *p,
                         const FKRelaxOptions *options) {
    FKRelaxResult result = {1,7,12,1e-11,0.1,0.02,FK_RELAX_NOT_STARTED};
    return relax_lbfgs(chain,p,options,&result,NULL) != 0 && cleared_result(&result);
}

static int test_invalid_numerics(void) {
    Lattice1d chain = {0}, empty = {0};
    RK4Workspace workspace = {0};
    FKParameters p = {1e-3,0.0};
    FKRelaxOptions options = {50,8,1e-10};
    int status = 1;
    if (create_lattice(&chain,8,8) || create_rk4_workspace(&chain,&workspace)) goto cleanup;
    initialize_nontrivial(&chain);
    int rejected = rejects_relax(&empty,&p,&options);
    FKRelaxOptions bad_options = options;
    bad_options.history = 0;
    rejected &= rejects_relax(&chain,&p,&bad_options);
    FKParameters bad_parameters = p;
    bad_parameters.g = -1.0;
    rejected &= rejects_relax(&chain,&bad_parameters,&options);
    Lattice1d malformed = chain;
    malformed.periods = 0;
    rejected &= rejects_relax(&malformed,&p,&options);
    malformed = chain;
    malformed.length = NAN;
    rejected &= rejects_relax(&malformed,&p,&options);
    check_limit("relax_invalid_inputs_rejected_result_cleared",rejected ? 0.0 : 1.0,0.0);

    Fields saved[8];
    const double bad_values[] = {NAN,INFINITY};
    rejected = 1;
    for (size_t bad = 0; bad < 2; ++bad) {
        initialize_nontrivial(&chain);
        if (bad == 0) chain.fields[3].u = bad_values[bad];
        else chain.fields[3].v = bad_values[bad];
        memcpy(saved,chain.fields,sizeof saved);
        rejected &= rejects_relax(&chain,&p,&options) && same_uv(&chain,saved);
    }
    check_limit("relax_nonfinite_state_rejected_unchanged",rejected ? 0.0 : 1.0,0.0);

    const double bad_timesteps[] = {0.0,-0.1,NAN};
    rejected = 1;
    initialize_nontrivial(&chain);
    memcpy(saved,chain.fields,sizeof saved);
    for (size_t bad = 0; bad < 3; ++bad) {
        rejected &= rk4_step(&chain,&p,&workspace,bad_timesteps[bad]) != 0 && same_uv(&chain,saved);
        rejected &= verlet_step(&chain,&p,bad_timesteps[bad]) != 0 && same_uv(&chain,saved);
    }
    check_limit("integrators_invalid_timestep_rejected_unchanged",rejected ? 0.0 : 1.0,0.0);
    rejected = 1;
    for (size_t bad = 0; bad < 2; ++bad) {
        initialize_nontrivial(&chain);
        if (bad == 0) chain.fields[3].u = bad_values[bad];
        else chain.fields[3].v = bad_values[bad];
        memcpy(saved,chain.fields,sizeof saved);
        rejected &= rk4_step(&chain,&p,&workspace,0.01) != 0 && same_uv(&chain,saved);
        rejected &= verlet_step(&chain,&p,0.01) != 0 && same_uv(&chain,saved);
    }
    check_limit("integrators_nonfinite_state_rejected_unchanged",rejected ? 0.0 : 1.0,0.0);
    status = 0;
cleanup:
    destroy_rk4_workspace(&workspace); destroy_lattice(&chain); return status;
}

static void initialize_nontrivial(Lattice1d *lattice) {
    initialize_uniform(lattice, 0.173);
    for (size_t i = 0; i < lattice->n; ++i)
        lattice->fields[i].u += 0.19*sin(0.73*(double)i) + 0.037*cos(1.1*(double)i);
}

static int test_boundary_and_invariance(void) {
    Lattice1d invalid = {0}, pair = {0}, chain = {0};
    FKParameters p = {0.0, 0.13};
    int status = 1;
    const int rejects_zero_n = create_lattice(&invalid, 0, 3) != 0;
    destroy_lattice(&invalid);
    const int rejects_zero_m = create_lattice(&invalid, 3, 0) != 0;
    destroy_lattice(&invalid);
    check_limit("invalid_lattice_creation", (!rejects_zero_n || !rejects_zero_m) ? 1.0 : 0.0, 0.0);
    if (create_lattice(&pair, 2, 3)) goto cleanup;
    pair.fields[0].u = 0.2;
    pair.fields[1].u = 0.45;
    double gradient[2], matrix[4];
    compute_gradient(&pair, &p, gradient);
    build_hessian(&pair, &p, matrix);
    const double expected_energy = 0.5*(pow(0.25-p.delta,2)+pow(0.75-p.delta,2));
    double error = fabs(compute_energy(&pair,&p).total - expected_energy);
    error = max_error_finite(error, fabs(gradient[0] - 0.5));
    error = max_error_finite(error, fabs(gradient[1] + 0.5));
    error = max_error_finite(error, fabs(matrix[0] - 2.0));
    error = max_error_finite(error, fabs(matrix[1] + 2.0));
    error = max_error_finite(error, fabs(matrix[2] + 2.0));
    error = max_error_finite(error, fabs(matrix[3] - 2.0));
    error = max_error_finite(error, fabs(unwrapped_displacement(&pair, -1) - (0.45-1.0)));
    error = max_error_finite(error, fabs(unwrapped_displacement(&pair, 2) - (0.2+1.0)));
    check_limit("two_particle_twisted_boundary", error, 1e-13);

    if (create_lattice(&chain, 11, 13)) goto cleanup;
    initialize_nontrivial(&chain);
    p.g = 0.013; p.delta = 0.17;
    double original_gradient[11], translated_gradient[11];
    compute_gradient(&chain, &p, original_gradient);
    const double energy = compute_energy(&chain, &p).total;
    for (size_t i = 0; i < chain.n; ++i) chain.fields[i].u += 3.0;
    compute_gradient(&chain, &p, translated_gradient);
    error = fabs(compute_energy(&chain,&p).total - energy);
    for (size_t i = 0; i < chain.n; ++i)
        error = max_error_finite(error, fabs(original_gradient[i]-translated_gradient[i]));
    check_limit("integer_translation_energy_and_force", error, 1e-12);

    p.delta = 0.0;
    const double c = compute_energy(&chain,&p).total;
    compute_gradient(&chain, &p, original_gradient);
    const double deltas[] = {-0.31, 0.0, 0.19, 0.47};
    error = 0.0;
    for (size_t d = 0; d < sizeof deltas / sizeof deltas[0]; ++d) {
        p.delta = deltas[d];
        const double exact = c - p.delta*(double)winding_charge(&chain)
                           + 0.5*(double)chain.n*p.delta*p.delta;
        error = max_error_finite(error, fabs(compute_energy(&chain,&p).total - exact));
        compute_gradient(&chain, &p, translated_gradient);
        for (size_t i = 0; i < chain.n; ++i)
            error = max_error_finite(error, fabs(original_gradient[i]-translated_gradient[i]));
    }
    check_limit("exact_mismatch_reweighting_and_gradient", error, 2e-12);
    status = 0;
cleanup:
    destroy_lattice(&invalid); destroy_lattice(&pair); destroy_lattice(&chain);
    return status;
}

static int test_derivatives(void) {
    Lattice1d chain = {0};
    FKParameters p = {0.013, 0.17};
    FILE *force_csv = open_output("force_fd.csv");
    FILE *hessian_csv = open_output("hessian_fd.csv");
    int status = 1;
    if (!force_csv || !hessian_csv || create_lattice(&chain, 11, 13)) goto cleanup;
    initialize_nontrivial(&chain);
    double gradient[11], vector[11], product[11], plus[11], minus[11], matrix[121];
    compute_gradient(&chain, &p, gradient);
    compute_forces(&chain, &p);
    double error = 0.0;
    for (size_t i = 0; i < chain.n; ++i) {
        error = max_error_finite(error, fabs(gradient[i]+chain.fields[i].force));
        vector[i] = sin(0.31*(double)i)+0.2*cos(0.87*(double)i);
    }
    check_limit("force_is_negative_gradient",error,1e-14);
    build_hessian(&chain,&p,matrix);
    apply_hessian(&chain,&p,vector,product);
    double symmetry = 0.0, dense_difference = 0.0;
    for (size_t i = 0; i < chain.n; ++i) {
        double sum = 0.0;
        for (size_t j = 0; j < chain.n; ++j) {
            symmetry = max_error_finite(symmetry,fabs(matrix[i*chain.n+j]-matrix[j*chain.n+i]));
            sum += matrix[i*chain.n+j]*vector[j];
        }
        dense_difference = max_error_finite(dense_difference,fabs(sum-product[i]));
    }
    check_limit("hessian_symmetry",symmetry,1e-14);
    check_limit("hessian_dense_vs_matrix_vector",dense_difference,1e-13);
    fprintf(force_csv,"h,rms_error,max_error\n");
    fprintf(hessian_csv,"h,rms_error,max_error\n");
    double best_force = DBL_MAX, best_hessian = DBL_MAX, coarse_force = 0.0;
    for (int exponent = 2; exponent <= 8; ++exponent) {
        const double h = pow(10.0,-(double)exponent);
        double square = 0.0, maximum = 0.0;
        for (size_t i = 0; i < chain.n; ++i) {
            const double saved = chain.fields[i].u;
            chain.fields[i].u = saved + h;
            const double ep = compute_energy(&chain,&p).total;
            chain.fields[i].u = saved - h;
            const double em = compute_energy(&chain,&p).total;
            chain.fields[i].u = saved;
            const double difference = (ep-em)/(2*h)-gradient[i];
            square += difference*difference;
            maximum = max_error_finite(maximum,fabs(difference));
        }
        fprintf(force_csv,"%.17g,%.17g,%.17g\n",h,sqrt(square/(double)chain.n),maximum);
        if (exponent == 2) coarse_force = maximum;
        best_force = isfinite(best_force) && isfinite(maximum) ?
            fmin(best_force,maximum) : INFINITY;
        for (size_t i = 0; i < chain.n; ++i) chain.fields[i].u += h*vector[i];
        compute_gradient(&chain,&p,plus);
        for (size_t i = 0; i < chain.n; ++i) chain.fields[i].u -= 2*h*vector[i];
        compute_gradient(&chain,&p,minus);
        for (size_t i = 0; i < chain.n; ++i) chain.fields[i].u += h*vector[i];
        square = maximum = 0.0;
        for (size_t i = 0; i < chain.n; ++i) {
            const double difference = (plus[i]-minus[i])/(2*h)-product[i];
            square += difference*difference;
            maximum = max_error_finite(maximum,fabs(difference));
        }
        fprintf(hessian_csv,"%.17g,%.17g,%.17g\n",h,sqrt(square/(double)chain.n),maximum);
        best_hessian = isfinite(best_hessian) && isfinite(maximum) ?
            fmin(best_hessian,maximum) : INFINITY;
    }
    check_limit("gradient_finite_difference_best",best_force,1e-7);
    check_limit("gradient_fd_improves_on_refinement",best_force/coarse_force,0.01);
    check_limit("hessian_vector_finite_difference_best",best_hessian,1e-7);
    status = 0;
cleanup:
    close_output(force_csv); close_output(hessian_csv); destroy_lattice(&chain);
    return status;
}

static int test_dispersion(void) {
    Lattice1d chain = {0};
    FILE *csv = open_output("dispersion.csv");
    int status = 1;
    if (!csv || create_lattice(&chain,32,32)) goto cleanup;
    initialize_uniform(&chain,0.0);
    fprintf(csv,"case,mode,q,omega2_numeric,omega2_exact,residual\n");
    double vector[32], product[32], max_error = 0.0, max_residual = 0.0;
    for (int example = 0; example < 2; ++example) {
        FKParameters p = {example ? 1e-3 : 0.0,0.0};
        for (size_t mode = 0; mode <= chain.n/2; ++mode) {
            const double q = 2*pi*(double)mode/(double)chain.n;
            double norm = 0.0, rayleigh = 0.0, residual = 0.0;
            for (size_t i = 0; i < chain.n; ++i) vector[i] = cos(q*(double)i);
            apply_hessian(&chain,&p,vector,product);
            for (size_t i = 0; i < chain.n; ++i) {
                norm += vector[i]*vector[i]; rayleigh += vector[i]*product[i];
            }
            rayleigh /= norm;
            const double exact = 4*pow(sin(0.5*q),2)+4*pi*pi*p.g;
            for (size_t i = 0; i < chain.n; ++i)
                residual += pow(product[i]-rayleigh*vector[i],2);
            residual = sqrt(residual/norm);
            max_error = max_error_finite(max_error,fabs(rayleigh-exact));
            max_residual = max_error_finite(max_residual,residual);
            fprintf(csv,"%s,%zu,%.17g,%.17g,%.17g,%.17g\n",
                example ? "commensurate" : "free",mode,q,rayleigh,exact,residual);
        }
    }
    check_limit("exact_free_and_commensurate_dispersion",max_error,1e-12);
    check_limit("exact_mode_hessian_residual",max_residual,1e-12);
    status = 0;
cleanup:
    close_output(csv); destroy_lattice(&chain); return status;
}

static int test_rk4(void) {
    Lattice1d chain = {0};
    RK4Workspace workspace = {0};
    FKParameters p = {0.0,0.0};
    FILE *csv = open_output("rk4_convergence.csv");
    int status = 1;
    if (!csv || create_lattice(&chain,32,32) || create_rk4_workspace(&chain,&workspace)) goto cleanup;
    fprintf(csv,"dt,steps,error,reduction,observed_order\n");
    const double amplitude = 0.01, q = 2*pi*7.0/(double)chain.n;
    const double omega = 2*sin(q/2), final_time = 10.0;
    const double timesteps[] = {0.2,0.1,0.05,0.025,0.0125};
    double previous_error = 0.0, final_order = 0.0;
    for (size_t d = 0; d < sizeof timesteps/sizeof timesteps[0]; ++d) {
        const double dt = timesteps[d];
        const size_t steps = (size_t)llround(final_time/dt);
        for (size_t i = 0; i < chain.n; ++i) {
            chain.fields[i].u = amplitude*cos(q*(double)i);
            chain.fields[i].v = 0.0;
        }
        for (size_t step = 0; step < steps; ++step)
            if (rk4_step(&chain,&p,&workspace,dt)) goto cleanup;
        double error = 0.0;
        for (size_t i = 0; i < chain.n; ++i) {
            const double u = amplitude*cos(q*(double)i)*cos(omega*final_time);
            const double v = -amplitude*omega*cos(q*(double)i)*sin(omega*final_time);
            error += pow(chain.fields[i].u-u,2)+pow(chain.fields[i].v-v,2);
        }
        error = sqrt(error/(2*(double)chain.n))/amplitude;
        const double reduction = d ? previous_error/error : 0.0;
        final_order = d ? log(reduction)/log(2.0) : 0.0;
        fprintf(csv,"%.17g,%zu,%.17g,%.17g,%.17g\n",dt,steps,error,reduction,final_order);
        previous_error = error;
    }
    check_limit("rk4_final_observed_order_distance_from_four",fabs(final_order-4.0),0.1);
    check_limit("rk4_finest_relative_mode_error",previous_error,1e-7);
    status = 0;
cleanup:
    close_output(csv); destroy_rk4_workspace(&workspace); destroy_lattice(&chain);
    return status;
}

static int write_configuration(const Lattice1d *chain, const char *case_name,
                                const char *seed) {
    char name[256];
    int count = snprintf(name,sizeof name,"config_%s_%s.csv",case_name,seed);
    if (count < 0 || (size_t)count >= sizeof name) return 1;
    FILE *csv = open_output(name);
    if (!csv) return 1;
    fprintf(csv,"index,x,u,v,force\n");
    for (size_t i = 0; i < chain->n; ++i)
        fprintf(csv,"%zu,%.17g,%.17g,%.17g,%.17g\n",i,(double)i+chain->fields[i].u,
            chain->fields[i].u,chain->fields[i].v,chain->fields[i].force);
    close_output(csv);
    return io_failure ? 1 : 0;
}

static int initialize_pilot(Lattice1d *chain, const FKParameters *p,
                            int seed_number) {
    const long j = winding_charge(chain);
    const double center = (double)chain->n/2+(seed_number == 1 ? 0.5 : 0.0);
    if (labs(j) == 1 && seed_number < 2)
        return initialize_kink(chain,p->g,center);
    if (labs(j) == 2 && seed_number < 2) {
        for (size_t i = 0; i < chain->n; ++i) {
            const double offset = seed_number == 1 ? 0.5 : 0.0;
            const double left = 2*pi*sqrt(p->g)*((double)i-(double)chain->n/4-offset);
            const double right = 2*pi*sqrt(p->g)*((double)i-3*(double)chain->n/4-offset);
            chain->fields[i].u = 2/pi*(atan(exp(left))+atan(exp(right)));
            chain->fields[i].v = 0.0;
        }
    } else {
        initialize_uniform(chain,j == 0 && seed_number == 0 ? 0.0 : 0.173);
        for (size_t i = 0; i < chain->n; ++i)
            chain->fields[i].u += 0.013*sin(2*pi*(double)i/(double)chain->n)
                                +0.007*sin(0.71*(double)i);
    }
    return 0;
}

static int run_pilot_minima(void) {
    const struct { const char *name; long j; double g; } cases[] = {
        {"commensurate",0,1e-3}, {"kink_g1e3",1,1e-3},
        {"antikink_g1e3",-1,1e-3}, {"twokink_g1e3",2,1e-3},
        {"kink_g1e4",1,1e-4}, {"kink_g1e2",1,1e-2}
    };
    const char *seeds[] = {"site","bond","uniform_perturbed"};
    FILE *summary = open_output("pilot_summary.csv");
    FILE *selected = open_output("selected_minima.csv");
    if (!summary || !selected) { close_output(summary); close_output(selected); return 1; }
    fprintf(summary,"case,N,j,g,seed,converged,iterations,max_force,energy,reference_relative,continuum_soliton_energy,relative_continuum_error\n");
    fprintf(selected,"case,seed,configuration_file,history_file,energy,max_force,continuum_soliton_energy,relative_continuum_error\n");
    double selected_energies[6] = {0}, continuum_errors[6] = {0};
    int status = 0;
    for (size_t c = 0; c < sizeof cases/sizeof cases[0]; ++c) {
        double best = DBL_MAX, best_force = DBL_MAX, best_error = NAN;
        int best_seed = -1;
        for (int seed = 0; seed < 3; ++seed) {
            Lattice1d chain = {0};
            FKParameters p = {cases[c].g,0.0};
            FKRelaxOptions options = {20000,12,1e-10};
            FKRelaxResult result = {0};
            char name[256];
            snprintf(name,sizeof name,"relax_%s_%s.csv",cases[c].name,seeds[seed]);
            FILE *log = open_output(name);
            if (!log || create_lattice(&chain,256,256+cases[c].j) ||
                initialize_pilot(&chain,&p,seed)) {
                close_output(log); destroy_lattice(&chain); status = 1; continue;
            }
            (void)relax_lbfgs(&chain,&p,&options,&result,log);
            close_output(log);
            const FKEnergy energy = compute_energy(&chain,&p);
            const double continuum = 4*sqrt(p.g)/pi*(double)labs(cases[c].j);
            const double continuum_error = continuum > 0 ? (energy.total-continuum)/continuum : 0.0;
            fprintf(summary,"%s,256,%ld,%.17g,%s,%d,%zu,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                cases[c].name,cases[c].j,p.g,seeds[seed],result.converged,result.iterations,
                result.max_force,energy.total,energy.reference_relative,continuum,continuum_error);
            if (write_configuration(&chain,cases[c].name,seeds[seed])) status = 1;
            if (result.converged && energy.total < best) {
                best = energy.total; best_force = result.max_force;
                best_seed = seed; best_error = continuum_error;
            }
            printf("PILOT %-18s %-18s converged=%d iterations=%zu max_force=%.4g E=%.12g\n",
                cases[c].name,seeds[seed],result.converged,result.iterations,result.max_force,energy.total);
            destroy_lattice(&chain);
        }
        char check_name[128];
        snprintf(check_name,sizeof check_name,"pilot_%s_selected_force",cases[c].name);
        check_limit(check_name,best_seed >= 0 ? best_force : INFINITY,1e-10);
        if (best_seed < 0) { status = 1; continue; }
        const double continuum = 4*sqrt(cases[c].g)/pi*(double)labs(cases[c].j);
        fprintf(selected,"%s,%s,config_%s_%s.csv,relax_%s_%s.csv,%.17g,%.17g,%.17g,%.17g\n",
                cases[c].name,seeds[best_seed],cases[c].name,seeds[best_seed],cases[c].name,
                seeds[best_seed],best,best_force,continuum,best_error);
        selected_energies[c] = best;
        continuum_errors[c] = fabs(best_error);
    }
    if (!status) {
        check_limit("kink_antikink_energy_symmetry",fabs(selected_energies[1]-selected_energies[2]),1e-10);
        check_limit("weak_pinning_continuum_energy_error",continuum_errors[4],0.005);
        check_limit("continuum_error_reduces_for_weaker_pinning",
                    continuum_errors[4]/continuum_errors[1],0.5);
        check_limit("two_kink_dilute_additivity_relative",
                    fabs(selected_energies[3]/(2*selected_energies[1])-1.0),1e-6);
    }
    close_output(summary); close_output(selected); return status;
}

static double kinetic_energy(const Lattice1d *chain) {
    double answer = 0.0;
    for (size_t i = 0; i < chain->n; ++i) answer += 0.5*chain->fields[i].v*chain->fields[i].v;
    return answer;
}

static int run_dynamics(void) {
    Lattice1d chain = {0}, verlet = {0};
    RK4Workspace workspace = {0};
    FKParameters p = {1e-3,0.0};
    FILE *trajectory = open_output("trajectory.csv");
    FILE *diagnostics = open_output("dynamics_diagnostics.csv");
    int status = 1;
    if (!trajectory || !diagnostics || create_lattice(&chain,64,64) ||
        create_lattice(&verlet,64,64) || create_rk4_workspace(&chain,&workspace)) goto cleanup;
    const double amplitude = 1e-4, dt = 0.01, q = 2*pi*4.0/(double)chain.n;
    FILE *configuration = open_output("dynamics_config.json");
    if (!configuration) goto cleanup;
    fprintf(configuration,"{\n  \"N\": 64, \"g\": %.17g, \"delta\": 0, \"mode\": 4,\n"
        "  \"amplitude\": %.17g, \"dt\": %.17g, \"T\": 100, \"sample_stride\": 10,\n"
        "  \"integrator\": \"full-system RK4\", \"crosscheck\": \"velocity Verlet\"\n}\n",p.g,amplitude,dt);
    close_output(configuration);
    for (size_t i = 0; i < chain.n; ++i) {
        chain.fields[i].u = amplitude*cos(q*(double)i);
        verlet.fields[i].u = chain.fields[i].u;
    }
    const double initial_energy = compute_energy(&chain,&p).total+kinetic_energy(&chain);
    double max_drift = 0.0, verlet_max_drift = 0.0, difference = 0.0;
    fprintf(trajectory,"step,time,index,u,v,force\n");
    fprintf(diagnostics,"step,time,energy,kinetic,total,relative_energy_drift,verlet_total,verlet_relative_energy_drift\n");
    for (size_t step = 0; step <= 10000; ++step) {
        if (step%10 == 0) {
            compute_forces(&chain,&p);
            const double potential = compute_energy(&chain,&p).total;
            const double kinetic = kinetic_energy(&chain);
            const double total = potential+kinetic;
            const double verlet_total = compute_energy(&verlet,&p).total+kinetic_energy(&verlet);
            const double drift = (total-initial_energy)/initial_energy;
            const double verlet_drift = (verlet_total-initial_energy)/initial_energy;
            max_drift = max_error_finite(max_drift,fabs(drift));
            verlet_max_drift = max_error_finite(verlet_max_drift,fabs(verlet_drift));
            fprintf(diagnostics,"%zu,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                step,(double)step*dt,potential,kinetic,total,drift,verlet_total,verlet_drift);
            for (size_t i = 0; i < chain.n; ++i)
                fprintf(trajectory,"%zu,%.17g,%zu,%.17g,%.17g,%.17g\n",step,(double)step*dt,
                    i,chain.fields[i].u,chain.fields[i].v,chain.fields[i].force);
        }
        if (step < 10000 && (rk4_step(&chain,&p,&workspace,dt) || verlet_step(&verlet,&p,dt))) goto cleanup;
    }
    for (size_t i = 0; i < chain.n; ++i)
        difference += pow(chain.fields[i].u-verlet.fields[i].u,2)+pow(chain.fields[i].v-verlet.fields[i].v,2);
    difference = sqrt(difference/(2*(double)chain.n))/amplitude;
    check_limit("rk4_nve_drift_over_excitation_energy",max_drift,1e-6);
    check_limit("verlet_nve_drift_over_excitation_energy",verlet_max_drift,1e-4);
    check_limit("rk4_verlet_final_relative_state_difference",difference,1e-3);
    status = 0;
cleanup:
    close_output(trajectory); close_output(diagnostics);
    destroy_rk4_workspace(&workspace); destroy_lattice(&chain); destroy_lattice(&verlet);
    return status;
}

int main(int argc, char **argv) {
    if (argc == 2) {
        output_directory = argv[1];
    } else if (argc == 3 && strcmp(argv[1],"validate") == 0) {
        output_directory = argv[2];
    } else {
        fprintf(stderr,"Usage: %s [validate] OUTPUT_DIRECTORY\n",argv[0]);
        return EXIT_FAILURE;
    }
    checks = open_output("validation_checks.csv");
    if (!checks) return EXIT_FAILURE;
    fprintf(checks,"check,metric,limit,passed\n");
    int status = 0;
    status |= test_invalid_numerics();
    status |= test_boundary_and_invariance();
    status |= test_derivatives();
    status |= test_dispersion();
    status |= test_rk4();
    status |= run_pilot_minima();
    status |= run_dynamics();
    close_output(checks);
    printf("Validation finished: %d failed scientific checks; I/O failure=%d; execution failure=%d.\n",
        failed_checks,io_failure,status);
    return failed_checks || io_failure || status ? EXIT_FAILURE : EXIT_SUCCESS;
}
