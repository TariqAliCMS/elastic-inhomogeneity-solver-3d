#include "globals.h"

void read_input(const char *fnin, const char *fnout);
void init_microstructure(void);
void init_displacement(void);
void elastic_solver(void);

/*
 * Driver for the 3D elastic inhomogeneity solver.
 * Usage: elastic_solver [input_params_file] [output_params_file]
 * Defaults to config/input_params.txt / output_params.txt.
 */
int main(int argc, char **argv)
{
    const char *fnin = (argc > 1) ? argv[1] : "config/input_params.txt";
    const char *fnout = (argc > 2) ? argv[2] : "output_params.txt";
    unsigned flag;

    fftw_init_threads();

    read_input(fnin, fnout);

    phi = malloc(sizeof(double) * nx * ny * nz);
    ux = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    uy = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    uz = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);

    sizescale = 1.0 / (double) (nx * ny * nz);

    flag = FFTW_ESTIMATE;
    if (fftw_flag == 1) flag = FFTW_MEASURE;
    if (fftw_flag == 2) flag = FFTW_PATIENT;
    if (fftw_flag == 3) flag = FFTW_EXHAUSTIVE;

    fftw_plan_with_nthreads(omp_get_max_threads());
    p_up = fftw_plan_dft_3d(nx, ny, nz, ux, ux, FFTW_FORWARD, flag);
    p_dn = fftw_plan_dft_3d(nx, ny, nz, ux, ux, FFTW_BACKWARD, flag);

    init_microstructure();
    init_displacement();
    elastic_solver();

    fftw_destroy_plan(p_up);
    fftw_destroy_plan(p_dn);

    free(phi);
    fftw_free(ux);
    fftw_free(uy);
    fftw_free(uz);

    fftw_cleanup_threads();
    fftw_cleanup();
    return 0;
}
