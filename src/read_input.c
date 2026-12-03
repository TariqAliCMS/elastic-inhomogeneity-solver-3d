#include "globals.h"

/*
 * Reads the run parameters from fnin (config/input_params.txt) and echoes
 * them to fnout (output_params.txt) for provenance. Each line is
 * "<label> <value...>" - the label is only for human readability, the
 * parser relies on line order, so keep input_params.txt fields in sync
 * with the fscanf calls below.
 */
void read_input(const char *fnin, const char *fnout)
{
    FILE *fpin, *fpout;
    char mode[32];
    char param[100];

    if (!(fpout = fopen(fnout, "w"))) {
        printf("File:%s could not be opened\n", fnout);
        exit(1);
    }
    fprintf(fpout, "The name of this file is : %s\n", fnout);
    fprintf(fpout, "Input is from            : %s\n", fnin);

    if (!(fpin = fopen(fnin, "r"))) {
        printf("File: %s could not be opened\n", fnin);
        exit(1);
    }

    if (fscanf(fpin, "%s%d", param, &nx));
    if (fscanf(fpin, "%s%d", param, &ny));
    if (fscanf(fpin, "%s%d", param, &nz));
    if (fscanf(fpin, "%s%lf", param, &dx));
    if (fscanf(fpin, "%s%lf", param, &dy));
    if (fscanf(fpin, "%s%lf", param, &dz));
    if (fscanf(fpin, "%s%lf", param, &ppt_size));
    if (fscanf(fpin, "%s%le%s%le%s%le", param, &C11m, param, &C12m, param, &C44m));
    if (fscanf(fpin, "%s%le%s%le%s%le", param, &C11p, param, &C12p, param, &C44p));
    if (fscanf(fpin, "%s%le", param, &epszero));
    if (fscanf(fpin, "%s%le%le%le%le%le%le", param,
               &sigappl_v[0], &sigappl_v[1], &sigappl_v[2],
               &sigappl_v[3], &sigappl_v[4], &sigappl_v[5]));
    if (fscanf(fpin, "%s%le%le%le%le%le%le", param,
               &hom_strain_v[0], &hom_strain_v[1], &hom_strain_v[2],
               &hom_strain_v[3], &hom_strain_v[4], &hom_strain_v[5]));
    if (fscanf(fpin, "%s%u", param, &fftw_flag));
    /* optional last line: load_mode strain|stress */
    if (fscanf(fpin, "%s%31s", param, mode) == 2) {
        if (strcmp(mode, "stress") == 0) load_mode = LOAD_STRESS;
        else if (strcmp(mode, "strain") == 0) load_mode = LOAD_STRAIN;
        else {
            fprintf(stderr, "load_mode must be 'strain' or 'stress', got '%s'\n", mode);
            exit(EXIT_FAILURE);
        }
    }
    fclose(fpin);

    printf("==================================================================\n");
    printf("*                3D ELASTIC INHOMOGENEITY SOLVER                *\n");
    printf("*              CMS Lab, Kookmin University                      *\n");
    printf("==================================================================\n");
    printf("nx=%d  ny=%d  nz=%d\n", nx, ny, nz);
    printf("dx=%le  dy=%le  dz=%le\n", dx, dy, dz);
    printf("Precipitate radius (ppt_size) = %le\n", ppt_size);
    printf("C11m = %le, C12m = %le, C44m = %le  (matrix)\n", C11m, C12m, C44m);
    printf("C11p = %le, C12p = %le, C44p = %le  (precipitate)\n", C11p, C12p, C44p);
    printf("epszero (eigenstrain) = %le\n", epszero);
    printf("Target applied macroscopic stress: %.3le %.3le %.3le %.3le %.3le %.3le\n",
           sigappl_v[0], sigappl_v[1], sigappl_v[2],
           sigappl_v[3], sigappl_v[4], sigappl_v[5]);
    printf("Applied homogeneous strain: %.3le %.3le %.3le %.3le %.3le %.3le\n",
           hom_strain_v[0], hom_strain_v[1], hom_strain_v[2],
           hom_strain_v[3], hom_strain_v[4], hom_strain_v[5]);
    if (load_mode == LOAD_STRESS)
        printf("-> load_mode stress: solving for the macroscopic strain that gives "
               "the target average stress (hom_strain_v is overridden).\n");
    else if (load_mode == LOAD_STRAIN)
        printf("-> load_mode strain: average strain fixed at hom_strain_v.\n");
    else if (sigappl_v[0] != 0.0 || sigappl_v[1] != 0.0 || sigappl_v[2] != 0.0)
        printf("-> normal applied stress is nonzero: solving for the macroscopic strain "
               "that produces it (hom_strain_v[0..2] above will be overridden).\n");
    printf("fftw_flag = %u\n", fftw_flag);

    fprintf(fpout, "load_mode %s\n", load_mode == LOAD_STRESS ? "stress" :
            load_mode == LOAD_STRAIN ? "strain" : "auto");
    fprintf(fpout, "nx %d\nny %d\nnz %d\n", nx, ny, nz);
    fprintf(fpout, "dx %le\ndy %le\ndz %le\n", dx, dy, dz);
    fprintf(fpout, "ppt_size %le\n", ppt_size);
    fprintf(fpout, "C11m %le C12m %le C44m %le\n", C11m, C12m, C44m);
    fprintf(fpout, "C11p %le C12p %le C44p %le\n", C11p, C12p, C44p);
    fprintf(fpout, "epszero %le\n", epszero);
    fprintf(fpout, "sigappl %le %le %le %le %le %le\n",
            sigappl_v[0], sigappl_v[1], sigappl_v[2],
            sigappl_v[3], sigappl_v[4], sigappl_v[5]);
    fprintf(fpout, "homstrain %le %le %le %le %le %le\n",
            hom_strain_v[0], hom_strain_v[1], hom_strain_v[2],
            hom_strain_v[3], hom_strain_v[4], hom_strain_v[5]);
    fprintf(fpout, "fftw_flag %u\n", fftw_flag);
    fclose(fpout);
}
