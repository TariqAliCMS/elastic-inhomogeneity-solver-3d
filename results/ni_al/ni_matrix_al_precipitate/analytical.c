#include <stdio.h>
#include <math.h>

/*
 * Closed-form (isotropic) Eshelby solution for a spherical precipitate with
 * a dilatational eigenstrain, embedded in an infinite matrix: Ni matrix
 * (alpha), Al precipitate (beta). Isotropic E/nu/K/mu below are the
 * Voigt-Reuss-Hill average of the single-crystal cubic elastic constants
 * used by the numerical solver (Simmons & Wang, "Single Crystal Elastic
 * Constants and Calculated Aggregate Properties", 1971):
 *   Ni: C11=246.5 GPa, C12=147.3 GPa, C44=124.7 GPa
 *   Al: C11=107.3 GPa, C12=60.9  GPa, C44=28.3  GPa
 * Case: Ni matrix / Al precipitate (compare against
 * results/ni_al/al_matrix_ni_precipitate/analytical.c, which is the same
 * closed form with alpha/beta swapped).
 */
int main() {
    double V_alpha = 0.294;    // Ni matrix Poisson ratio (Hill average)
    double V_beta  = 0.346;    // Al precipitate Poisson ratio (Hill average)
    double E_alpha = 222.9e09; // Ni matrix Young's modulus (Hill average)
    double E_beta  = 70.4e09;  // Al precipitate Young's modulus (Hill average)
    double R0 = 12e-6;         // Precipitate radius, matches config/input_params.txt ppt_size
    double et = 0.01;          // Eigenstrain (misfit strain), matches epszero

    double meu_alpha = 86.16e09; // Ni matrix shear modulus (Hill average)
    double meu_beta  = 26.14e09; // Al precipitate shear modulus (Hill average)

    double K_alpha = 180.37e09;  // Ni matrix bulk modulus (exact for cubic symmetry)
    double K_beta  = 76.37e09;   // Al precipitate bulk modulus (exact for cubic symmetry)

    printf("meu_alpha (Ni): %lf\n", meu_alpha);
    printf("meu_beta  (Al): %lf\n", meu_beta);
    printf("K_alpha   (Ni): %lf\n", K_alpha);
    printf("K_beta    (Al): %lf\n", K_beta);

    int MN = 64;
    double NL1 = 1.0e-6;

    double x[1000];
    double Sigma11[1000];
    double Sigma22[1000];
    double A = (-12.0 * meu_alpha * K_beta * et) / (3.0 * K_beta + 4.0 * meu_alpha);
    for (int i = 0; i < MN; i++) {
        x[i] = i * NL1;
        if (x[i] <= R0) {
            Sigma11[i] = A;
            Sigma22[i] = A;
        } else {
            Sigma11[i] = (-A / 2.0) * pow(R0 / x[i], 3);
            Sigma22[i] = (-12.0 * meu_alpha * K_beta * et * R0 * R0 * R0)
                       / ((3.0 * K_beta + 4.0 * meu_alpha) * (x[i] * x[i] * x[i]));
        }
    }

    FILE *fp = fopen("ana_stress.txt", "w");
    for (int i = 0; i < MN; i++) {
        fprintf(fp, "%d\t%d\t%le\t%le\n", -i, i, Sigma11[i], Sigma22[i]);
    }
    fclose(fp);

    return 0;
}
