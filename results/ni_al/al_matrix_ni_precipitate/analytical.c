#include <stdio.h>
#include <math.h>

/*
 * Closed-form (isotropic) Eshelby solution for a spherical precipitate with
 * a dilatational eigenstrain, embedded in an infinite matrix: Al-equivalent
 * matrix (alpha), Ni-equivalent precipitate (beta) - the reverse of
 * results/ni_al/ni_matrix_al_precipitate/analytical.c, same closed form
 * with alpha/beta swapped.
 *
 * The numerical solver uses ISOTROPIC-EQUIVALENT cubic constants here, not
 * the real Ni/Al single-crystal constants: same bulk/shear modulus (K, G)
 * as the Voigt-Reuss-Hill average of the real Ni/Al constants (Simmons &
 * Wang, 1971), but with C44 set to exactly (C11-C12)/2 so the Zener
 * anisotropy ratio is exactly 1 (perfectly isotropic) - see
 * results/ni_al/gap_decomposition/ for the real, anisotropic constants and
 * how much anisotropy alone accounts for the (now largely closed) gap.
 * E/nu/K/mu below are unchanged from the real Ni/Al Hill average, since
 * that average is exactly what the isotropic-equivalent constants target.
 */
int main() {
    double V_alpha = 0.346;    // Al matrix Poisson ratio (Hill average)
    double V_beta  = 0.294;    // Ni precipitate Poisson ratio (Hill average)
    double E_alpha = 70.4e09;  // Al matrix Young's modulus (Hill average)
    double E_beta  = 222.9e09; // Ni precipitate Young's modulus (Hill average)
    double R0 = 24e-6;         // Precipitate radius, matches input_params.txt ppt_size
    double et = 0.01;          // Eigenstrain (misfit strain), matches epszero

    double meu_alpha = 26.14e09; // Al matrix shear modulus (Hill average)
    double meu_beta  = 86.16e09; // Ni precipitate shear modulus (Hill average)

    double K_alpha = 76.37e09;   // Al matrix bulk modulus (exact for cubic symmetry)
    double K_beta  = 180.37e09;  // Ni precipitate bulk modulus (exact for cubic symmetry)

    printf("meu_alpha (Al-equiv): %lf\n", meu_alpha);
    printf("meu_beta  (Ni-equiv): %lf\n", meu_beta);
    printf("K_alpha   (Al-equiv): %lf\n", K_alpha);
    printf("K_beta    (Ni-equiv): %lf\n", K_beta);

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
