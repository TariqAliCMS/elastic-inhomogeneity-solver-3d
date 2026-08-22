#include <stdio.h>
#include <math.h>

/*
 * Closed-form (isotropic) Eshelby solution for a spherical precipitate with
 * a dilatational eigenstrain, embedded in an infinite matrix: Ni-equivalent
 * matrix (alpha), Al-equivalent precipitate (beta).
 *
 * The numerical solver uses ISOTROPIC-EQUIVALENT cubic constants here, not
 * the real Ni/Al single-crystal constants: same bulk/shear modulus (K, G)
 * as the Voigt-Reuss-Hill average of the real Ni/Al constants (Simmons &
 * Wang, 1971), but with C44 set to exactly (C11-C12)/2 so the Zener
 * anisotropy ratio is exactly 1 (perfectly isotropic). This makes the
 * numerical solver's material match this analytical formula's isotropic
 * assumption exactly, rather than approximately - see
 * results/ni_al/gap_decomposition/ for a comparison against the real,
 * anisotropic Ni/Al constants and how much that anisotropy alone accounts
 * for the (now largely closed) gap.
 * E/nu/K/mu below are unchanged from the real Ni/Al Hill average, since
 * that average is exactly what the isotropic-equivalent constants target.
 * Case: Ni-equivalent matrix / Al-equivalent precipitate (compare against
 * results/ni_al/al_matrix_ni_precipitate/analytical.c, which is the same
 * closed form with alpha/beta swapped).
 */
int main() {
    double V_alpha = 0.294;    // Ni matrix Poisson ratio (Hill average)
    double V_beta  = 0.346;    // Al precipitate Poisson ratio (Hill average)
    double E_alpha = 222.9e09; // Ni matrix Young's modulus (Hill average)
    double E_beta  = 70.4e09;  // Al precipitate Young's modulus (Hill average)
    double R0 = 24e-6;         // Precipitate radius, matches config/input_params.txt ppt_size
    double et = 0.01;          // Eigenstrain (misfit strain), matches epszero

    double meu_alpha = 86.16e09; // Ni matrix shear modulus (Hill average)
    double meu_beta  = 26.14e09; // Al precipitate shear modulus (Hill average)

    double K_alpha = 180.37e09;  // Ni matrix bulk modulus (exact for cubic symmetry)
    double K_beta  = 76.37e09;   // Al precipitate bulk modulus (exact for cubic symmetry)

    printf("meu_alpha (Ni-equiv): %lf\n", meu_alpha);
    printf("meu_beta  (Al-equiv): %lf\n", meu_beta);
    printf("K_alpha   (Ni-equiv): %lf\n", K_alpha);
    printf("K_beta    (Al-equiv): %lf\n", K_beta);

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
