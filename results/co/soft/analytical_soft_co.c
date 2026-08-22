#include <stdio.h>

int main() {
    // Define the parameters
    double V_alpha = 0.31      ; // Poisson ratio
    double V_beta =  0.29; // Poisson ratio
    double E_alpha =  213.0e09      ; // Young Modulus
    double E_beta = 200.0e09   ; // Young Modulus
    double R0 = 12e-6; // Inclusion radius
    double et = 0.01; // Transformational strain
    double meu_alpha =   81.3e09  ;
    double meu_beta =  74.80e09    ;
    
    //double meu_alpha = E_alpha / (2.0 * (1.0 + V_alpha));
    //double meu_beta = E_beta / (2.0 * (1.0 + V_beta));

    printf("meu_alpha: %lf\n", meu_alpha);
    printf("meu_beta: %lf\n", meu_beta);

    // lame constant
    double Lambda_alpha = (E_alpha * V_alpha) / ((1 + V_alpha) * (1 - 2.0 * V_alpha));
    double Lambda_beta = (E_beta * V_beta) / ((1 + V_beta) * (1 - 2.0 * V_beta));

    printf("Lambda_alpha: %lf\n", Lambda_alpha);
    printf("Lambda_beta: %lf\n", Lambda_beta);

   // double K_alpha = (3 * Lambda_alpha + 2 * meu_alpha) / 3; // bulk Modulus
   // double K_beta = (3 * Lambda_beta + 2 * meu_beta) / 3; // bulk Modulus
    
    double K_alpha =  192.0e09    ; // bulk Modulus
    double K_beta = 183.0e09    ; // bulk Modulus

   // double L = 0.00002;
    int MN = 128;
    //double NL1 = L / MN;
    double NL1 = 1.0e-6;  
    double L = NL1 * MN;
    printf("K_alpha: %lf\n", K_alpha);
    printf("K_beta: %lf\n", K_beta);

    double x[1000];
    double Sigma11[1000];
    double Sigma22[1000];
	double A = (-12.0 * meu_alpha * K_beta * et) / (3.0 * K_beta + 4.0 * meu_alpha);
    for (int i = 0; i < MN; i++) {
        x[i] = (i ) * NL1;
        if (x[i] <= R0) {
            Sigma11[i] = A;
            Sigma22[i] = A;
        } else {
            Sigma11[i] = (-A/2.0)*(pow ((R0/(x[i])),3));
            Sigma22[i] = (-12 * meu_alpha * K_beta * et * R0 * R0 * R0) / ((3 * K_beta + 4 * meu_alpha) * (x[i] * x[i] * x[i]));
        }
    }   
    FILE *fp;
    fp = fopen("ana_soft_co.txt", "w");
    for (int i = 0; i < MN; i++) {
    fprintf(fp, "%d\t%d\t%le\t%le\t%le\n" , -i,i , Sigma11[i], Sigma22[i] );
    }


   return 0;
}

