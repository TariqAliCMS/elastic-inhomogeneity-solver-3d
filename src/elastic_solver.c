#include "globals.h"

/* Strain in Fourier space from displacement: strain_ij(k) = i*k_(i,j) u(k), Voigt notation. */
static void compute_strain(fftw_complex *ux_k, fftw_complex *uy_k, fftw_complex *uz_k,
                            fftw_complex *e0, fftw_complex *e1, fftw_complex *e2,
                            fftw_complex *e3, fftw_complex *e4, fftw_complex *e5)
{
    int i, j, k, l;
    double nk[3];

    for (i = 0; i < nx; i++) {
        nk[0] = (i < nx / 2) ? (double) i * dkx : (double) (i - nx) * dkx;
        for (j = 0; j < ny; j++) {
            nk[1] = (j < ny / 2) ? (double) j * dky : (double) (j - ny) * dky;
            for (k = 0; k < nz; k++) {
                nk[2] = (k < nz / 2) ? (double) k * dkz : (double) (k - nz) * dkz;
                l = k + nz * (j + i * ny);

                e0[l][RE] = -1.0 * ux_k[l][IM] * nk[0];
                e1[l][RE] = -1.0 * uy_k[l][IM] * nk[1];
                e2[l][RE] = -1.0 * uz_k[l][IM] * nk[2];
                e3[l][RE] = -1.0 * (uy_k[l][IM] * nk[2] + uz_k[l][IM] * nk[1]);
                e4[l][RE] = -1.0 * (ux_k[l][IM] * nk[2] + uz_k[l][IM] * nk[0]);
                e5[l][RE] = -1.0 * (ux_k[l][IM] * nk[1] + uy_k[l][IM] * nk[0]);

                e0[l][IM] = ux_k[l][RE] * nk[0];
                e1[l][IM] = uy_k[l][RE] * nk[1];
                e2[l][IM] = uz_k[l][RE] * nk[2];
                e3[l][IM] = uy_k[l][RE] * nk[2] + uz_k[l][RE] * nk[1];
                e4[l][IM] = ux_k[l][RE] * nk[2] + uz_k[l][RE] * nk[0];
                e5[l][IM] = ux_k[l][RE] * nk[1] + uy_k[l][RE] * nk[0];
            }
        }
    }
}

/*
 * Polarization stress ts = C(phi):(eig - hom_strain) - Cin:strain, where
 * Cin = C(phi) - Chom is the local contrast against the reference medium.
 * Computed in place: (str_v0..5) hold strain in, polarization stress out.
 */
static void compute_polarization_stress(fftw_complex *str_v0, fftw_complex *str_v1, fftw_complex *str_v2,
                                         fftw_complex *str_v3, fftw_complex *str_v4, fftw_complex *str_v5)
{
    int i, j, k, l;
    double e_temp, hphi, Ct11, Ct12, Ct44, Cin11, Cin12, Cin44, eig11, eig22, eig33;
    double temp_v[6];

    for (i = 0; i < nx; i++) {
        for (j = 0; j < ny; j++) {
            for (k = 0; k < nz; k++) {
                l = k + nz * (j + i * ny);
                e_temp = phi[l];
                hphi = e_temp * e_temp * e_temp * (6.0 * e_temp * e_temp - 15.0 * e_temp + 10.0);

                Ct11 = Chom11 + Chet11 * (2.0 * hphi - 1.0);
                Ct12 = Chom12 + Chet12 * (2.0 * hphi - 1.0);
                Ct44 = Chom44 + Chet44 * (2.0 * hphi - 1.0);

                Cin11 = Ct11 - Chom11;
                Cin12 = Ct12 - Chom12;
                Cin44 = Ct44 - Chom44;

                eig11 = epszero * hphi;
                eig22 = epszero * hphi;
                eig33 = epszero * hphi;

                temp_v[0] = str_v0[l][RE];
                temp_v[1] = str_v1[l][RE];
                temp_v[2] = str_v2[l][RE];
                temp_v[3] = str_v3[l][RE];
                temp_v[4] = str_v4[l][RE];
                temp_v[5] = str_v5[l][RE];

                str_v0[l][RE] = Ct11 * (eig11 - hom_strain_v[0]) - Cin11 * temp_v[0]
                              + Ct12 * (eig22 - hom_strain_v[1]) - Cin12 * temp_v[1]
                              + Ct12 * (eig33 - hom_strain_v[2]) - Cin12 * temp_v[2];

                str_v1[l][RE] = Ct12 * (eig11 - hom_strain_v[0]) - Cin12 * temp_v[0]
                              + Ct11 * (eig22 - hom_strain_v[1]) - Cin11 * temp_v[1]
                              + Ct12 * (eig33 - hom_strain_v[2]) - Cin12 * temp_v[2];

                str_v2[l][RE] = Ct12 * (eig11 - hom_strain_v[0]) - Cin12 * temp_v[0]
                              + Ct12 * (eig22 - hom_strain_v[1]) - Cin12 * temp_v[1]
                              + Ct11 * (eig33 - hom_strain_v[2]) - Cin11 * temp_v[2];

                str_v3[l][RE] = Ct44 * (-1.0 * hom_strain_v[3]) - Cin44 * temp_v[3];
                str_v4[l][RE] = Ct44 * (-1.0 * hom_strain_v[4]) - Cin44 * temp_v[4];
                str_v5[l][RE] = Ct44 * (-1.0 * hom_strain_v[5]) - Cin44 * temp_v[5];

                str_v0[l][IM] = str_v1[l][IM] = str_v2[l][IM] = 0.0;
                str_v3[l][IM] = str_v4[l][IM] = str_v5[l][IM] = 0.0;
            }
        }
    }
}

/*
 * Updates the displacement from the polarization stress via the reference
 * medium's Green's operator (Moulinec-Suquet "basic scheme"):
 *   unew(k) = -i * Gamma0(k) : ts(k)
 * Computed in place: (str_v0..5) hold polarization stress in, are
 * overwritten with the resulting strain by the following compute_strain
 * call at the caller.
 */
static void update_displacement(fftw_complex *str_v0, fftw_complex *str_v1, fftw_complex *str_v2,
                                 fftw_complex *str_v3, fftw_complex *str_v4, fftw_complex *str_v5,
                                 fftw_complex *unewx, fftw_complex *unewy, fftw_complex *unewz)
{
    int i, j, k, l;
    double omega0, omega1, omega2, omega3, omega4, omega5;
    double adjomega[6], det_omega, invomega_v[6], n[3];
    fftw_complex stmp_v[6], fk10, fk20, fk30;

    for (i = 0; i < nx; i++) {
        n[0] = (i < nx / 2) ? (double) i * dkx : (double) (i - nx) * dkx;
        for (j = 0; j < ny; j++) {
            n[1] = (j < ny / 2) ? (double) j * dky : (double) (j - ny) * dky;
            for (k = 0; k < nz; k++) {
                n[2] = (k < nz / 2) ? (double) k * dkz : (double) (k - nz) * dkz;
                l = k + nz * (j + i * ny);

                invomega_v[0] = Chom11 * n[0] * n[0] + Chom44 * n[1] * n[1] + Chom44 * n[2] * n[2];
                invomega_v[1] = Chom44 * n[0] * n[0] + Chom11 * n[1] * n[1] + Chom44 * n[2] * n[2];
                invomega_v[2] = Chom44 * n[0] * n[0] + Chom44 * n[1] * n[1] + Chom11 * n[2] * n[2];
                invomega_v[3] = (Chom12 + Chom44) * n[2] * n[1];
                invomega_v[4] = (Chom12 + Chom44) * n[2] * n[0];
                invomega_v[5] = (Chom12 + Chom44) * n[0] * n[1];

                det_omega = invomega_v[0] * (invomega_v[1] * invomega_v[2] - invomega_v[3] * invomega_v[3])
                          - invomega_v[5] * (invomega_v[5] * invomega_v[2] - invomega_v[4] * invomega_v[3])
                          + invomega_v[4] * (invomega_v[5] * invomega_v[3] - invomega_v[4] * invomega_v[1]);

                adjomega[0] = invomega_v[1] * invomega_v[2] - invomega_v[3] * invomega_v[3];
                adjomega[1] = invomega_v[0] * invomega_v[2] - invomega_v[4] * invomega_v[4];
                adjomega[2] = invomega_v[0] * invomega_v[1] - invomega_v[5] * invomega_v[5];
                adjomega[3] = -(invomega_v[0] * invomega_v[3] - invomega_v[4] * invomega_v[5]);
                adjomega[4] = invomega_v[5] * invomega_v[3] - invomega_v[4] * invomega_v[1];
                adjomega[5] = -(invomega_v[5] * invomega_v[2] - invomega_v[4] * invomega_v[3]);

                if (fabs(det_omega) > 1.0e-06) {
                    omega0 = adjomega[0] / det_omega;
                    omega1 = adjomega[1] / det_omega;
                    omega2 = adjomega[2] / det_omega;
                    omega3 = adjomega[3] / det_omega;
                    omega4 = adjomega[4] / det_omega;
                    omega5 = adjomega[5] / det_omega;
                } else {
                    omega0 = omega1 = omega2 = omega3 = omega4 = omega5 = 0.0;
                }

                stmp_v[0][RE] = str_v0[l][RE]; stmp_v[1][RE] = str_v1[l][RE]; stmp_v[2][RE] = str_v2[l][RE];
                stmp_v[3][RE] = str_v3[l][RE]; stmp_v[4][RE] = str_v4[l][RE]; stmp_v[5][RE] = str_v5[l][RE];
                stmp_v[0][IM] = str_v0[l][IM]; stmp_v[1][IM] = str_v1[l][IM]; stmp_v[2][IM] = str_v2[l][IM];
                stmp_v[3][IM] = str_v3[l][IM]; stmp_v[4][IM] = str_v4[l][IM]; stmp_v[5][IM] = str_v5[l][IM];

                fk10[RE] = stmp_v[0][RE] * n[0] + stmp_v[5][RE] * n[1] + stmp_v[4][RE] * n[2];
                fk20[RE] = stmp_v[5][RE] * n[0] + stmp_v[1][RE] * n[1] + stmp_v[3][RE] * n[2];
                fk30[RE] = stmp_v[4][RE] * n[0] + stmp_v[3][RE] * n[1] + stmp_v[2][RE] * n[2];
                fk10[IM] = stmp_v[0][IM] * n[0] + stmp_v[5][IM] * n[1] + stmp_v[4][IM] * n[2];
                fk20[IM] = stmp_v[5][IM] * n[0] + stmp_v[1][IM] * n[1] + stmp_v[3][IM] * n[2];
                fk30[IM] = stmp_v[4][IM] * n[0] + stmp_v[3][IM] * n[1] + stmp_v[2][IM] * n[2];

                unewx[l][RE] = omega0 * fk10[IM] + omega5 * fk20[IM] + omega4 * fk30[IM];
                unewy[l][RE] = omega5 * fk10[IM] + omega1 * fk20[IM] + omega3 * fk30[IM];
                unewz[l][RE] = omega4 * fk10[IM] + omega3 * fk20[IM] + omega2 * fk30[IM];

                unewx[l][IM] = -1.0 * (omega0 * fk10[RE] + omega5 * fk20[RE] + omega4 * fk30[RE]);
                unewy[l][IM] = -1.0 * (omega5 * fk10[RE] + omega1 * fk20[RE] + omega3 * fk30[RE]);
                unewz[l][IM] = -1.0 * (omega4 * fk10[RE] + omega3 * fk20[RE] + omega2 * fk30[RE]);
            }
        }
    }
}

static double squared_disp_diff(fftw_complex *unewx, fftw_complex *unewy, fftw_complex *unewz,
                                 fftw_complex *ux, fftw_complex *uy, fftw_complex *uz)
{
    int i, j, k, l;
    double total = 0.0;
    for (i = 0; i < nx; i++)
        for (j = 0; j < ny; j++)
            for (k = 0; k < nz; k++) {
                l = k + nz * (j + i * ny);
                total += pow(unewx[l][RE] - ux[l][RE], 2.0)
                       + pow(unewy[l][RE] - uy[l][RE], 2.0)
                       + pow(unewz[l][RE] - uz[l][RE], 2.0);
            }
    return total;
}

static void copy_disp(fftw_complex *unewx, fftw_complex *unewy, fftw_complex *unewz,
                       fftw_complex *ux, fftw_complex *uy, fftw_complex *uz)
{
    int i, j, k, l;
    for (i = 0; i < nx; i++)
        for (j = 0; j < ny; j++)
            for (k = 0; k < nz; k++) {
                l = k + nz * (j + i * ny);
                ux[l][RE] = unewx[l][RE]; uy[l][RE] = unewy[l][RE]; uz[l][RE] = unewz[l][RE];
                ux[l][IM] = unewx[l][IM]; uy[l][IM] = unewy[l][IM]; uz[l][IM] = unewz[l][IM];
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
 * Solves the inhomogeneous elastic inclusion problem by the Moulinec-Suquet
 * FFT iterative scheme, starting from the homogeneous-medium displacement
 * guess (ux/uy/uz, set by init_displacement()). Iterates strain -> polarization
 * stress -> updated displacement until the displacement field converges,
 * then evaluates the Cauchy stress and writes a 1D slice through the
 * precipitate center to Sigma.txt.
 */
void elastic_solver(void)
{
    int i, j, k, l, iter = 1;
    int converged = 0;
    double disperror;
    double *sigma_v[3];
    FILE *fp;

    str_v0 = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    str_v1 = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    str_v2 = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    str_v3 = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    str_v4 = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    str_v5 = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);

    unewx = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    unewy = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);
    unewz = fftw_malloc(sizeof(fftw_complex) * nx * ny * nz);

    sigma_v[0] = malloc(sizeof(double) * nx * ny * nz);
    sigma_v[1] = malloc(sizeof(double) * nx * ny * nz);
    sigma_v[2] = malloc(sizeof(double) * nx * ny * nz);

    fftw_execute_dft(p_up, ux, ux);
    fftw_execute_dft(p_up, uy, uy);
    fftw_execute_dft(p_up, uz, uz);

    compute_strain(ux, uy, uz, str_v0, str_v1, str_v2, str_v3, str_v4, str_v5);

    fftw_execute_dft(p_dn, str_v0, str_v0);
    fftw_execute_dft(p_dn, str_v1, str_v1);
    fftw_execute_dft(p_dn, str_v2, str_v2);
    fftw_execute_dft(p_dn, str_v3, str_v3);
    fftw_execute_dft(p_dn, str_v4, str_v4);
    fftw_execute_dft(p_dn, str_v5, str_v5);
    fftw_execute_dft(p_dn, ux, ux);
    fftw_execute_dft(p_dn, uy, uy);
    fftw_execute_dft(p_dn, uz, uz);

    normalize_field(str_v0, sizescale); normalize_field(str_v1, sizescale); normalize_field(str_v2, sizescale);
    normalize_field(str_v3, sizescale); normalize_field(str_v4, sizescale); normalize_field(str_v5, sizescale);
    normalize_field(ux, sizescale); normalize_field(uy, sizescale); normalize_field(uz, sizescale);

    while (!converged) {
        compute_polarization_stress(str_v0, str_v1, str_v2, str_v3, str_v4, str_v5);

        fftw_execute_dft(p_up, str_v0, str_v0);
        fftw_execute_dft(p_up, str_v1, str_v1);
        fftw_execute_dft(p_up, str_v2, str_v2);
        fftw_execute_dft(p_up, str_v3, str_v3);
        fftw_execute_dft(p_up, str_v4, str_v4);
        fftw_execute_dft(p_up, str_v5, str_v5);

        update_displacement(str_v0, str_v1, str_v2, str_v3, str_v4, str_v5, unewx, unewy, unewz);
        compute_strain(unewx, unewy, unewz, str_v0, str_v1, str_v2, str_v3, str_v4, str_v5);

        fftw_execute_dft(p_dn, unewx, unewx);
        fftw_execute_dft(p_dn, unewy, unewy);
        fftw_execute_dft(p_dn, unewz, unewz);
        fftw_execute_dft(p_dn, str_v0, str_v0);
        fftw_execute_dft(p_dn, str_v1, str_v1);
        fftw_execute_dft(p_dn, str_v2, str_v2);
        fftw_execute_dft(p_dn, str_v3, str_v3);
        fftw_execute_dft(p_dn, str_v4, str_v4);
        fftw_execute_dft(p_dn, str_v5, str_v5);

        normalize_field(unewx, sizescale); normalize_field(unewy, sizescale); normalize_field(unewz, sizescale);
        normalize_field(str_v0, sizescale); normalize_field(str_v1, sizescale); normalize_field(str_v2, sizescale);
        normalize_field(str_v3, sizescale); normalize_field(str_v4, sizescale); normalize_field(str_v5, sizescale);

        disperror = sqrt(squared_disp_diff(unewx, unewy, unewz, ux, uy, uz));
        printf("iter=%d error=%le\n", iter, disperror);

        if (disperror < TOLERANCE) {
            printf("Convergence achieved at iteration %d\n", iter);
            converged = 1;
        }
        iter++;
        copy_disp(unewx, unewy, unewz, ux, uy, uz);
    }

    for (i = 0; i < nx; i++) {
        for (j = 0; j < ny; j++) {
            for (k = 0; k < nz; k++) {
                l = k + nz * (j + i * ny);
                double e_temp = phi[l];
                double hphi = e_temp * e_temp * e_temp * (6.0 * e_temp * e_temp - 15.0 * e_temp + 10.0);
                double eig11 = epszero * hphi;
                double eig22 = eig11, eig33 = eig11;
                double Ct11 = Chom11 + Chet11 * (2.0 * hphi - 1.0);
                double Ct12 = Chom12 + Chet12 * (2.0 * hphi - 1.0);

                sigma_v[0][l] = Ct11 * (str_v0[l][RE] + hom_strain_v[0] - eig11)
                              + Ct12 * (str_v1[l][RE] + hom_strain_v[1] - eig22)
                              + Ct12 * (str_v2[l][RE] + hom_strain_v[2] - eig33);

                sigma_v[1][l] = Ct12 * (str_v0[l][RE] + hom_strain_v[0] - eig11)
                              + Ct11 * (str_v1[l][RE] + hom_strain_v[1] - eig22)
                              + Ct12 * (str_v2[l][RE] + hom_strain_v[2] - eig33);

                sigma_v[2][l] = Ct12 * (str_v0[l][RE] + hom_strain_v[0] - eig11)
                              + Ct12 * (str_v1[l][RE] + hom_strain_v[1] - eig22)
                              + Ct11 * (str_v2[l][RE] + hom_strain_v[2] - eig33);
            }
        }
    }

    fp = fopen("Sigma.txt", "w");
    for (j = 0; j < ny; j++) {
        l = nz / 2 + nz * (j + nx / 2 * ny);
        fprintf(fp, "%d\t%lf\t%lf\t%lf\n", j, sigma_v[0][l], sigma_v[1][l], sigma_v[2][l]);
    }
    fclose(fp);

    fftw_free(str_v0); fftw_free(str_v1); fftw_free(str_v2);
    fftw_free(str_v3); fftw_free(str_v4); fftw_free(str_v5);
    fftw_free(unewx); fftw_free(unewy); fftw_free(unewz);
    free(sigma_v[0]); free(sigma_v[1]); free(sigma_v[2]);
}
