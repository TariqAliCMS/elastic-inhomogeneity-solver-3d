#include "globals.h"

/*
 * Builds the homogeneous-medium eigenstress from the dilatational
 * eigenstrain epszero * h(phi), where h is a smoothstep interpolation of
 * the precipitate indicator field phi (0 in the matrix, 1 in the
 * precipitate, smoothly blended across the interface).
 */
static void compute_eigenstress_hom(fftw_complex *eigsts00, fftw_complex *eigsts10, fftw_complex *eigsts20)
{
    int i, j, k, l;
    double eig11, eig22, eig33, hphi, e_temp;

    for (i = 0; i < nx; i++) {
        for (j = 0; j < ny; j++) {
            for (k = 0; k < nz; k++) {
                l = k + nz * (j + i * ny);
                e_temp = phi[l];
                hphi = e_temp * e_temp * e_temp * (6.0 * e_temp * e_temp - 15.0 * e_temp + 10.0);

                eig11 = epszero * hphi;
                eig22 = epszero * hphi;
                eig33 = epszero * hphi;

                eigsts00[l][RE] = Chom11 * eig11 + Chom12 * eig22 + Chom12 * eig33;
                eigsts10[l][RE] = Chom12 * eig11 + Chom11 * eig22 + Chom12 * eig33;
                eigsts20[l][RE] = Chom12 * eig11 + Chom12 * eig22 + Chom11 * eig33;

                eigsts00[l][IM] = 0.0;
                eigsts10[l][IM] = 0.0;
                eigsts20[l][IM] = 0.0;
            }
        }
    }
}

/*
 * Solves for the zeroth-order (homogeneous reference medium) displacement
 * in Fourier space: u(k) = -i * Gamma0(k) : eigenstress(k), where Gamma0 is
 * the inverse acoustic tensor of the cubic reference medium.
 */
static void compute_uzero(fftw_complex *eigsts00, fftw_complex *eigsts10, fftw_complex *eigsts20)
{
    int i, j, k, l;
    double adjomega[6], det_omega, omega[6];
    double nk[3];
    fftw_complex eig[3], fk10, fk20, fk30;

    for (i = 0; i < nx; i++) {
        nk[0] = (i < nx / 2) ? (double) i * dkx : (double) (i - nx) * dkx;
        for (j = 0; j < ny; j++) {
            nk[1] = (j < ny / 2) ? (double) j * dky : (double) (j - ny) * dky;
            for (k = 0; k < nz; k++) {
                nk[2] = (k < nz / 2) ? (double) k * dkz : (double) (k - nz) * dkz;
                l = k + nz * (j + i * ny);

                double invomega[6];
                invomega[0] = Chom11 * nk[0] * nk[0] + Chom44 * nk[1] * nk[1] + Chom44 * nk[2] * nk[2];
                invomega[1] = Chom44 * nk[0] * nk[0] + Chom11 * nk[1] * nk[1] + Chom44 * nk[2] * nk[2];
                invomega[2] = Chom44 * nk[0] * nk[0] + Chom44 * nk[1] * nk[1] + Chom11 * nk[2] * nk[2];
                invomega[3] = (Chom12 + Chom44) * nk[1] * nk[2];
                invomega[4] = (Chom12 + Chom44) * nk[0] * nk[2];
                invomega[5] = (Chom12 + Chom44) * nk[0] * nk[1];

                det_omega = invomega[0] * (invomega[1] * invomega[2] - invomega[3] * invomega[3])
                          - invomega[5] * (invomega[5] * invomega[2] - invomega[4] * invomega[3])
                          + invomega[4] * (invomega[5] * invomega[3] - invomega[4] * invomega[1]);

                adjomega[0] = invomega[1] * invomega[2] - invomega[3] * invomega[3];
                adjomega[1] = invomega[0] * invomega[2] - invomega[4] * invomega[4];
                adjomega[2] = invomega[0] * invomega[1] - invomega[5] * invomega[5];
                adjomega[3] = -(invomega[0] * invomega[3] - invomega[4] * invomega[5]);
                adjomega[4] = invomega[5] * invomega[3] - invomega[4] * invomega[1];
                adjomega[5] = -(invomega[5] * invomega[2] - invomega[4] * invomega[3]);

                if (fabs(det_omega) > 1.0e-06) {
                    for (int m = 0; m < 6; m++)
                        omega[m] = adjomega[m] / det_omega;
                } else {
                    for (int m = 0; m < 6; m++)
                        omega[m] = 0.0;
                }

                eig[0][RE] = eigsts00[l][RE];
                eig[1][RE] = eigsts10[l][RE];
                eig[2][RE] = eigsts20[l][RE];
                eig[0][IM] = eigsts00[l][IM];
                eig[1][IM] = eigsts10[l][IM];
                eig[2][IM] = eigsts20[l][IM];

                fk10[RE] = eig[0][RE] * nk[0];
                fk20[RE] = eig[1][RE] * nk[1];
                fk30[RE] = eig[2][RE] * nk[2];
                fk10[IM] = eig[0][IM] * nk[0];
                fk20[IM] = eig[1][IM] * nk[1];
                fk30[IM] = eig[2][IM] * nk[2];

                ux[l][RE] = omega[0] * fk10[IM] + omega[5] * fk20[IM] + omega[4] * fk30[IM];
                uy[l][RE] = omega[5] * fk10[IM] + omega[1] * fk20[IM] + omega[3] * fk30[IM];
                uz[l][RE] = omega[4] * fk10[IM] + omega[3] * fk20[IM] + omega[2] * fk30[IM];

                ux[l][IM] = -1.0 * (omega[0] * fk10[RE] + omega[5] * fk20[RE] + omega[4] * fk30[RE]);
                uy[l][IM] = -1.0 * (omega[5] * fk10[RE] + omega[1] * fk20[RE] + omega[3] * fk30[RE]);
                uz[l][IM] = -1.0 * (omega[4] * fk10[RE] + omega[3] * fk20[RE] + omega[2] * fk30[RE]);
            }
        }
    }
}

static void normalize_field(fftw_complex *x, double scale)
{
    int i, j, k, l;
    for (i = 0; i < nx; i++)
        for (j = 0; j < ny; j++)
            for (k = 0; k < nz; k++) {
                l = k + nz * (j + i * ny);
                x[l][RE] *= scale;
                x[l][IM] *= scale;
            }
}

/*
 * Computes the initial displacement guess ux/uy/uz that InhomElast()'s
 * FFT iteration then refines, and writes it to disp.txt.
 */
void init_displacement(void)
{
    FILE *fp;
    int i, k, l;

    compute_eigenstress_hom(ux, uy, uz);

    fftw_execute_dft(p_up, ux, ux);
    fftw_execute_dft(p_up, uy, uy);
    fftw_execute_dft(p_up, uz, uz);

    compute_uzero(ux, uy, uz);

    fftw_execute_dft(p_dn, ux, ux);
    fftw_execute_dft(p_dn, uy, uy);
    fftw_execute_dft(p_dn, uz, uz);

    normalize_field(ux, sizescale);
    normalize_field(uy, sizescale);
    normalize_field(uz, sizescale);

    fp = fopen("disp.txt", "w");
    for (i = 0; i < nx; i++) {
        for (k = 0; k < nz; k++) {
            l = k + nz * (ny / 2 + i * ny);
            fprintf(fp, "%d\t%d\t%lf\t%lf\t%lf\n", i, k, ux[l][RE], uy[l][RE], uz[l][RE]);
        }
        fprintf(fp, "\n");
    }
    fclose(fp);
}
