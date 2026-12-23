#include "fk.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

/* Termination is part of the campaign data contract. These checks supplement
 * the unchanged scientific validation rather than altering its archived CSVs. */
int main(void) {
    Lattice1d chain = {0};
    FKParameters p = {0.0,0.0};
    FKRelaxOptions options = {20000,12,1e-10};
    FKRelaxResult result = {0};
    int failed = 0, checked = 0;
    if (create_lattice(&chain,8,9)) return 1;

    initialize_uniform(&chain,0.173);
    const int free_status = relax_lbfgs(&chain,&p,&options,&result,NULL);
    failed += !(free_status == 0 && result.converged && result.iterations == 0 &&
        result.evaluations == 1 && result.termination == FK_RELAX_CONVERGED &&
        fabs(result.final_energy-0.0625) < 1e-15);
    ++checked;

    for (size_t i = 0; i < chain.n; ++i)
        chain.fields[i].u += 0.19*sin(0.73*(double)i);
    Fields saved[8];
    memcpy(saved,chain.fields,sizeof(saved));
    p.g = 0.001;
    options.max_iterations = 0;
    const int limited_status = relax_lbfgs(&chain,&p,&options,&result,NULL);
    int unchanged = 1;
    for (size_t i = 0; i < chain.n; ++i)
        unchanged &= chain.fields[i].u == saved[i].u;
    failed += !(limited_status != 0 && !result.converged && unchanged &&
        result.iterations == 0 && result.evaluations == 1 &&
        result.termination == FK_RELAX_ITERATION_LIMIT &&
        result.max_force > options.force_tolerance);
    ++checked;

    options.history = 0;
    failed += !(relax_lbfgs(&chain,&p,&options,&result,NULL) != 0 &&
        result.termination == FK_RELAX_INVALID_INPUT && result.evaluations == 0);
    ++checked;
    options.history = 12;
    chain.fields[2].u = NAN;
    failed += !(relax_lbfgs(&chain,&p,&options,&result,NULL) != 0 &&
        result.termination == FK_RELAX_INVALID_INPUT && result.evaluations == 0);
    ++checked;

    /* /dev/full is a POSIX test fixture; skip this one on other systems. */
    FILE *full = fopen("/dev/full","w");
    if (full) {
        initialize_uniform(&chain,0.173);
        (void)setvbuf(full,NULL,_IONBF,0);
        failed += !(relax_lbfgs(&chain,&p,&options,&result,full) != 0 &&
            result.termination == FK_RELAX_IO_ERROR && !result.converged);
        ++checked;
        (void)fclose(full);
    }
    failed += strcmp(relax_termination_name(FK_RELAX_LINE_SEARCH_FAILED),
        "line_search_failed") != 0;
    ++checked;
    destroy_lattice(&chain);
    printf("Equilibrium termination contract: %d checks, %d failures.\n",checked,failed);
    return failed ? 1 : 0;
}
