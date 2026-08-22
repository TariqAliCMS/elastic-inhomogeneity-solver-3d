#include "globals.h"

/*
 * Builds a smooth (tanh-profile) spherical precipitate centered in the
 * periodic box, and derives the reference-medium (Chom) and heterogeneity
 * (Chet) cubic elastic constants used by the FFT iteration:
 *   Chom = average(matrix, precipitate), Chet = 0.5*(precipitate - matrix)
 */
void init_microstructure(void)
{
    int i, j, k, l;
    double out_val = 0.0, in_val = 1.0;
    double delta = 3 * dx;

    for (i = 0; i < nx; i++) {
        for (j = 0; j < ny; j++) {
            for (k = 0; k < nz; k++) {
                double x = (i - nx / 2) * dx;
                double y = (j - ny / 2) * dy;
                double z = (k - nz / 2) * dz;
                double mod_r = sqrt(x * x + y * y + z * z);
                l = k + nz * (j + i * ny);
                phi[l] = 0.5 * (in_val - out_val) * (tanh((PI * (ppt_size - mod_r)) / delta) + 1.0) + out_val;
            }
        }
    }

    printf("C11m=%le\tC12m=%le\tC44m=%le\n", C11m, C12m, C44m);
    printf("C11p=%le\tC12p=%le\tC44p=%le\n", C11p, C12p, C44p);

    Chom11 = 0.5 * (C11p + C11m);
    Chom12 = 0.5 * (C12p + C12m);
    Chom44 = 0.5 * (C44p + C44m);

    Chet11 = 0.5 * (C11p - C11m);
    Chet12 = 0.5 * (C12p - C12m);
    Chet44 = 0.5 * (C44p - C44m);

    dkx = 2.0 * PI / ((double) nx * dx);
    dky = 2.0 * PI / ((double) ny * dy);
    dkz = 2.0 * PI / ((double) nz * dz);

    FILE *fp = fopen("init.txt", "w");
    for (j = 0; j < ny; j++) {
        l = nz / 2 + nz * (j + nx / 2 * ny);
        fprintf(fp, "%d\t%lf\n", j, phi[l]);
    }
    fclose(fp);
}
