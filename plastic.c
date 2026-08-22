#include "binary.h"

void plastic (){

//void Calc_uzero();

//void InhomElast();


	
void Calc_uzero_pl();

void InhomElast_pl();

void calc_schmidtTensor();

int i,j,k,l;
char fn1[100];
FILE *fp2;
double q[12][12];

double *rss0, *rss1, *rss2, *rss3, *rss4, *rss5;
double *rss6, *rss7, *rss8, *rss9, *rss10, *rss11;

double *crss_0m, *crss_1m, *crss_2m, *crss_3m, *crss_4m, *crss_5m;
double *crss_6m, *crss_7m, *crss_8m, *crss_9m, *crss_10m, *crss_11m;

double *crss_0mnw, *crss_1mnw, *crss_2mnw, *crss_3mnw, *crss_4mnw, *crss_5mnw;
double *crss_6mnw, *crss_7mnw, *crss_8mnw, *crss_9mnw, *crss_10mnw, *crss_11mnw;

double *gamma_0, *gamma_1, *gamma_2, *gamma_3, *gamma_4, *gamma_5;
double *gamma_6, *gamma_7, *gamma_8, *gamma_9, *gamma_10, *gamma_11;


double *crss_0p, *crss_1p, *crss_2p, *crss_3p, *crss_4p, *crss_5p;
double *crss_6p, *crss_7p, *crss_8p, *crss_9p, *crss_10p, *crss_11p;

double *crss_0pnw, *crss_1pnw, *crss_2pnw, *crss_3pnw, *crss_4pnw, *crss_5pnw;
double *crss_6pnw, *crss_7pnw, *crss_8pnw, *crss_9pnw, *crss_10pnw, *crss_11pnw;

double *gamma_0p, *gamma_1p, *gamma_2p, *gamma_3p, *gamma_4p, *gamma_5p;
double *gamma_6p, *gamma_7p, *gamma_8p, *gamma_9p, *gamma_10p, *gamma_11p;

double *plastic0_nw, *plastic1_nw, *plastic2_nw, *plastic3_nw, *plastic4_nw, *plastic5_nw;

int Pflag;
double h0 =37.10; 
double h0p= 18550.7;
double crss_sat= 4.4;
double crss_satp= 148.4;
double gamma= 0.001;
double hardeIndx= 2.0;
double strain_rste= 5.0 ;
double crss0= 0.928;
double crss0p= 74.20; 

double simulation_time;
int counter, pltime, ncounter, initcounter;
int prt = 1.0;


double error0, error1, error2, error3, error4, error5;
double error6, error7, error8, error9, error10, error11;
double maxerror0, maxerror1, maxerror2, maxerror3, maxerror4, maxerror5;
double maxerror6, maxerror7, maxerror8, maxerror9, maxerror10, maxerror11;

      rss0 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss1 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss2 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss3 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss4 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss5 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss6 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss7 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss8 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss9 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss10 = (double *)malloc(sizeof(double)*nx*ny*nz); 
      rss11 = (double *)malloc(sizeof(double)*nx*ny*nz); 
    
 crss_0m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_1m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_2m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_3m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_4m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_5m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_6m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_7m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_8m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_9m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_10m = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_11m = (double*) malloc (nx * ny * nz * sizeof (double));

 crss_0mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_1mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_2mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_3mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_4mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_5mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_6mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_7mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_8mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_9mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_10mnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_11mnw = (double*) malloc (nx * ny * nz * sizeof (double));

 gamma_0 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_1 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_2 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_3 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_4 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_5 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_6 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_7 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_8 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_9 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_10 = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_11 = (double*) malloc (nx * ny * nz * sizeof (double));


 crss_0p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_1p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_2p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_3p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_4p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_5p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_6p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_7p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_8p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_9p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_10p = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_11p = (double*) malloc (nx * ny * nz * sizeof (double));

 crss_0pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_1pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_2pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_3pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_4pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_5pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_6pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_7pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_8pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_9pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_10pnw = (double*) malloc (nx * ny * nz * sizeof (double));
 crss_11pnw = (double*) malloc (nx * ny * nz * sizeof (double));

 gamma_0p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_1p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_2p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_3p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_4p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_5p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_6p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_7p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_8p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_9p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_10p = (double*) malloc (nx * ny * nz * sizeof (double));
 gamma_11p = (double*) malloc (nx * ny * nz * sizeof (double));

 plastic0_nw = (double*) malloc (nx * ny * nz * sizeof (double));
 plastic1_nw = (double*) malloc (nx * ny * nz * sizeof (double));
 plastic2_nw = (double*) malloc (nx * ny * nz * sizeof (double));
 plastic3_nw = (double*) malloc (nx * ny * nz * sizeof (double));
 plastic4_nw = (double*) malloc (nx * ny * nz * sizeof (double));
 plastic5_nw = (double*) malloc (nx * ny * nz * sizeof (double));






    for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
              l = k + nz * (j + i * ny);
              rss0[l] = 0.0; 
              rss1[l] = 0.0; 
              rss2[l] = 0.0; 
              rss3[l] = 0.0; 
              rss4[l] = 0.0; 
              rss5[l] = 0.0; 
              rss6[l] = 0.0; 
              rss7[l] = 0.0; 
              rss8[l] = 0.0; 
              rss9[l] = 0.0; 
              rss10[l] = 0.0; 
              rss11[l] = 0.0; 

	gamma_0[l] = 0.0;
	gamma_1[l] = 0.0;
	gamma_2[l] = 0.0;
	gamma_3[l] = 0.0;
	gamma_4[l] = 0.0;
	gamma_5[l] = 0.0;
	gamma_6[l] = 0.0;
	gamma_7[l] = 0.0;
	gamma_8[l] = 0.0;
	gamma_9[l] = 0.0;
	gamma_10[l] = 0.0;
	gamma_11[l] = 0.0;




         crss_0m[l] = 0.0;
         crss_1m[l] = 0.0;
         crss_2m[l] = 0.0;
         crss_3m[l] = 0.0;
         crss_4m[l] = 0.0;
         crss_5m[l] = 0.0;
         crss_6m[l] = 0.0;
         crss_7m[l] = 0.0;
         crss_8m[l] = 0.0;
         crss_9m[l] = 0.0;
         crss_10m[l] = 0.0;
         crss_11m[l] = 0.0;

         crss_0mnw[l] = 0.0;
         crss_1mnw[l] = 0.0;
         crss_2mnw[l] = 0.0;
         crss_3mnw[l] = 0.0;
         crss_4mnw[l] = 0.0;
         crss_5mnw[l] = 0.0;
         crss_6mnw[l] = 0.0;
         crss_7mnw[l] = 0.0;
         crss_8mnw[l] = 0.0;
         crss_9mnw[l] = 0.0;
         crss_10mnw[l] = 0.0;
         crss_11mnw[l] = 0.0;


	gamma_0p[l] = 0.0;
	gamma_1p[l] = 0.0;
	gamma_2p[l] = 0.0;
	gamma_3p[l] = 0.0;
	gamma_4p[l] = 0.0;
	gamma_5p[l] = 0.0;
	gamma_6p[l] = 0.0;
	gamma_7p[l] = 0.0;
	gamma_8p[l] = 0.0;
	gamma_9p[l] = 0.0;
	gamma_10p[l] = 0.0;
	gamma_11p[l] = 0.0;




         crss_0p[l] = 0.0;
         crss_1p[l] = 0.0;
         crss_2p[l] = 0.0;
         crss_3p[l] = 0.0;
         crss_4p[l] = 0.0;
         crss_5p[l] = 0.0;
         crss_6p[l] = 0.0;
         crss_7p[l] = 0.0;
         crss_8p[l] = 0.0;
         crss_9p[l] = 0.0;
         crss_10p[l] = 0.0;
         crss_11p[l] = 0.0;

         crss_0pnw[l] = 0.0;
         crss_1pnw[l] = 0.0;
         crss_2pnw[l] = 0.0;
         crss_3pnw[l] = 0.0;
         crss_4pnw[l] = 0.0;
         crss_5pnw[l] = 0.0;
         crss_6pnw[l] = 0.0;
         crss_7pnw[l] = 0.0;
         crss_8pnw[l] = 0.0;
         crss_9pnw[l] = 0.0;
         crss_10pnw[l] = 0.0;
         crss_11pnw[l] = 0.0;

         plastic0_nw[l] = 0.0;
         plastic1_nw[l] = 0.0;
         plastic2_nw[l] = 0.0;
         plastic3_nw[l] = 0.0;
         plastic4_nw[l] = 0.0;
         plastic5_nw[l] = 0.0;


	 }
       }
    }       



 calc_schmidtTensor();

 Pflag = 1;
// label1:
//      Calc_uzero_pl();
//      InhomElast_pl();

//......calculate rss.......//
printf("calculate rss");

 for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
            l = k + nz * (j + i * ny);
            rss0[l]  = sigma_v[0][l]*sgl[0][0] + sigma_v[1][l]*sgl[0][1] + sigma_v[2][l]*sgl[0][2]
		     + 2.0*(sigma_v[3][l]*sgl[0][3] + sigma_v[4][l]*sgl[0][4] + sigma_v[5][l]*sgl[0][5]);

            rss1[l]  = sigma_v[0][l]*sgl[1][0] + sigma_v[1][l]*sgl[1][1] + sigma_v[2][l]*sgl[1][2]
		     + 2.0*(sigma_v[3][l]*sgl[1][3] + sigma_v[4][l]*sgl[1][4] + sigma_v[5][l]*sgl[1][5]);


            rss2[l]  = sigma_v[0][l]*sgl[2][0] + sigma_v[1][l]*sgl[2][1] + sigma_v[2][l]*sgl[2][2]
		     + 2.0*(sigma_v[3][l]*sgl[2][3] + sigma_v[4][l]*sgl[2][4] + sigma_v[5][l]*sgl[2][5]);


            rss3[l]  = sigma_v[0][l]*sgl[3][0] + sigma_v[1][l]*sgl[3][1] + sigma_v[2][l]*sgl[3][2]
		     + 2.0*(sigma_v[3][l]*sgl[3][3] + sigma_v[4][l]*sgl[3][4] + sigma_v[5][l]*sgl[3][5]);


            rss4[l]  = sigma_v[0][l]*sgl[4][0] + sigma_v[1][l]*sgl[4][1] + sigma_v[2][l]*sgl[4][2]
		     + 2.0*(sigma_v[3][l]*sgl[4][3] + sigma_v[4][l]*sgl[4][4] + sigma_v[5][l]*sgl[4][5]);


            rss5[l]  = sigma_v[0][l]*sgl[5][0] + sigma_v[1][l]*sgl[5][1] + sigma_v[2][l]*sgl[5][2]
		     + 2.0*(sigma_v[3][l]*sgl[5][3] + sigma_v[4][l]*sgl[5][4] + sigma_v[5][l]*sgl[5][5]);


            rss6[l]  = sigma_v[0][l]*sgl[6][0] + sigma_v[1][l]*sgl[6][1] + sigma_v[2][l]*sgl[6][2]
		     + 2.0*(sigma_v[3][l]*sgl[6][3] + sigma_v[4][l]*sgl[6][4] + sigma_v[5][l]*sgl[6][5]);



            rss7[l]  = sigma_v[0][l]*sgl[7][0] + sigma_v[1][l]*sgl[7][1] + sigma_v[2][l]*sgl[7][2]
		     + 2.0*(sigma_v[3][l]*sgl[7][3] + sigma_v[4][l]*sgl[7][4] + sigma_v[5][l]*sgl[7][5]);



            rss8[l]  = sigma_v[0][l]*sgl[8][0] + sigma_v[1][l]*sgl[8][1] + sigma_v[2][l]*sgl[8][2]
		     + 2.0*(sigma_v[3][l]*sgl[8][3] + sigma_v[4][l]*sgl[8][4] + sigma_v[5][l]*sgl[8][5]);



            rss9[l]  = sigma_v[0][l]*sgl[9] [0] + sigma_v[1][l]*sgl[9][1] + sigma_v[2][l]*sgl[9][2]
		     + 2.0*(sigma_v[3][l]*sgl[9][3] + sigma_v[4][l]*sgl[9][4] + sigma_v[5][l]*sgl[9][5]);



            rss10[l]  = sigma_v[0][l]*sgl[10][0] + sigma_v[1][l]*sgl[10][1] + sigma_v[2][l]*sgl[10][2]
		     + 2.0*(sigma_v[3][l]*sgl[10][3] + sigma_v[4][l]*sgl[10][4] + sigma_v[5][l]*sgl[10][5]);



            rss11[l]  = sigma_v[0][l]*sgl[11][0] + sigma_v[1][l]*sgl[11][1] + sigma_v[2][l]*sgl[11][2]
		     + 2.0*(sigma_v[3][l]*sgl[11][3] + sigma_v[4][l]*sgl[11][4] + sigma_v[5][l]*sgl[11][5]);

	 }
       } 	 
     }  

/*FILE *fp;
fp = fopen ("rss.txt", "w");
for (i = 0; i < nx; i++){
    l = nz/2 + nz * (ny/2 + i * ny);
    fprintf(fp, "%d\t%lf\n", i, rss1[l]);

}
fclose(fp);*/

//.......Calculate latent/self hardeing ...........//
    for (i = 0; i < 12; i++){
       for (j = 0; j < 12; j++){
           if (i!= j)
             q[i][j] = 1.4;
           else
	     q[i][j] = 1.0;	  
       }
     }
    
 simulation_time = 0.0;
 counter = 0;
 ncounter = 0;
 initcounter = 0;
 int iter = 1;
 if (Pflag == 1){
    for (counter = 0; counter <= pltime; counter++) {
        ncounter = counter + initcounter;

         for (i = 0; i < nx; i++){
      for (j = 0; j < ny; j++){
       for (k = 0; k < nz; k++){
           l = k + nz * (j + i  * ny);
	  
           crss_0mnw[l] = crss_0m[l] + del_t1p*(q[0][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[0][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[0][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[0][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[0][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[0][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[0][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[0][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[0][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[0][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[0][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[0][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;
          
           crss_1mnw[l] = crss_1m[l] + del_t1p*(q[1][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[1][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[1][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[1][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[1][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[1][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[1][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[1][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[1][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[1][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[1][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[1][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l]));// + crss0;
          
           crss_2mnw[l] = crss_2m[l] + del_t1p*(q[2][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[2][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[2][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[2][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[2][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[2][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[2][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[2][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[2][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[2][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[2][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[2][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;
          
           crss_3mnw[l] = crss_3m[l] + del_t1p*(q[3][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[3][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[3][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[3][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[3][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[3][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[3][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[3][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[3][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[3][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[3][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[3][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;
          
            crss_4mnw[l] = crss_4m[l] + del_t1p*(q[4][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[4][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[4][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[4][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[4][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[4][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[4][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[4][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[4][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[4][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[4][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[4][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;
       
           crss_5mnw[l] = crss_5m[l] + del_t1p*(q[5][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[5][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[5][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[5][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[5][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[5][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[5][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[5][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[5][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[5][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[5][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[5][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;

            crss_6mnw[l] = crss_6m[l] + del_t1p*(q[6][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[6][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[6][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[6][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[6][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[6][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[6][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[6][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[6][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[6][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[6][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[6][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;


            crss_7mnw[l] = crss_7m[l] + del_t1p*(q[7][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[7][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[7][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[7][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[7][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[7][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[7][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[7][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[7][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[7][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[7][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[7][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;


             crss_8mnw[l] = crss_8m[l] + del_t1p*(q[8][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[8][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[8][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[8][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[8][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[8][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[8][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[8][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[8][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[8][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[8][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[8][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;


             crss_9mnw[l] = crss_9m[l] + del_t1p*(q[9][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[9][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[9][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[9][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[9][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[9][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[9][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[9][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[9][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[9][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[9][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[9][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;

             crss_10mnw[l] = crss_10m[l] + del_t1p*(q[10][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[10][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[10][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[10][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[10][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[10][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[10][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[10][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[10][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[10][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[10][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[10][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;

            crss_11mnw[l] = crss_11m[l] + del_t1p*(q[11][0] *(h0 * pow((1.0 - (crss_0m[l]/crss_sat)), hardeIndx))*fabs(gamma_0[l])
		       + q[11][1] *(h0 * pow((1.0 - (crss_1m[l]/crss_sat)), hardeIndx))*fabs(gamma_1[l])
		       + q[11][2] *(h0 * pow((1.0 - (crss_2m[l]/crss_sat)), hardeIndx))*fabs(gamma_2[l])
		       + q[11][3] *(h0 * pow((1.0 - (crss_3m[l]/crss_sat)), hardeIndx))*fabs(gamma_3[l])
		       + q[11][4] *(h0 * pow((1.0 - (crss_4m[l]/crss_sat)), hardeIndx))*fabs(gamma_4[l])
		       + q[11][5] *(h0 * pow((1.0 - (crss_5m[l]/crss_sat)), hardeIndx))*fabs(gamma_5[l])
		       + q[11][6] *(h0 * pow((1.0 - (crss_6m[l]/crss_sat)), hardeIndx))*fabs(gamma_6[l])
		       + q[11][7] *(h0 * pow((1.0 - (crss_7m[l]/crss_sat)), hardeIndx))*fabs(gamma_7[l])
		       + q[11][8] *(h0 * pow((1.0 - (crss_8m[l]/crss_sat)), hardeIndx))*fabs(gamma_8[l])
		       + q[11][9] *(h0 * pow((1.0 - (crss_9m[l]/crss_sat)), hardeIndx))*fabs(gamma_9[l])
		       + q[11][10]*(h0 * pow((1.0 - (crss_10m[l]/crss_sat)),hardeIndx))*fabs(gamma_10[l])
		       + q[11][11]*(h0 * pow((1.0 - (crss_11m[l]/crss_sat)),hardeIndx))*fabs(gamma_11[l])
		       );// + crss0;

       }
      }
    }  
    
    
    for (i = 0; i < nx; i++){
      for (j = 0; j < ny; j++){
       for (k = 0; k < nz; k++){
           l = k + nz * (j + i  * ny);
           crss_0m[l] = crss_0mnw[l] + crss0;
           crss_1m[l] = crss_1mnw[l] + crss0;
           crss_2m[l] = crss_2mnw[l] + crss0;
           crss_3m[l] = crss_3mnw[l] + crss0;
           crss_4m[l] = crss_4mnw[l] + crss0;
           crss_5m[l] = crss_5mnw[l] + crss0;
           crss_6m[l] = crss_6mnw[l] + crss0;
           crss_7m[l] = crss_7mnw[l] + crss0;
           crss_8m[l] = crss_8mnw[l] + crss0;
           crss_9m[l] = crss_9mnw[l] + crss0;
           crss_10m[l] = crss_10mnw[l] +  crss0;
           crss_11m[l] = crss_11mnw[l] + crss0;
        }
       }
     } 
    
     printf ( "calculate precipitate crss\n");
 for (i = 0; i < nx; i++){
      for (j = 0; j < ny; j++){
       for (k = 0; k < nz; k++){
           l = k + nz * (j + i  * ny);
	  
           crss_0pnw[l] = crss_0p[l] + del_t1p*(q[0][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[0][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[0][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[0][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[0][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[0][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[0][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[0][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[0][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[0][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[0][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[0][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;
          
           crss_1pnw[l] = crss_1p[l] + del_t1p*(q[1][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[1][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[1][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[1][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[1][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[1][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[1][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[1][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[1][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[1][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[1][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[1][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l]));// + crss0;
          
           crss_2pnw[l] = crss_2p[l] + del_t1p*(q[2][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[2][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[2][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[2][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[2][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[2][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[2][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[2][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[2][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[2][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[2][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[2][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;
          
           crss_3pnw[l] = crss_3p[l] + del_t1p*(q[3][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[3][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[3][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[3][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[3][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[3][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[3][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[3][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[3][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[3][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[3][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[3][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;
          
            crss_4pnw[l] = crss_4p[l] + del_t1p*(q[4][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[4][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[4][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[4][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[4][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[4][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[4][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[4][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[4][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[4][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[4][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[4][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;
       
           crss_5pnw[l] = crss_5p[l] + del_t1p*(q[5][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[5][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[5][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[5][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[5][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[5][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[5][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[5][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[5][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[5][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[5][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[5][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;

            crss_6pnw[l] = crss_6p[l] + del_t1p*(q[6][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[6][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[6][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[6][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[6][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[6][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[6][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[6][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[6][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[6][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[6][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[6][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;


            crss_7pnw[l] = crss_7p[l] + del_t1p*(q[7][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[7][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[7][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[7][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[7][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[7][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[7][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[7][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[7][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[7][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[7][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[7][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;


             crss_8pnw[l] = crss_8p[l] + del_t1p*(q[8][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[8][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[8][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[8][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[8][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[8][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[8][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[8][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[8][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[8][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[8][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[8][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;


             crss_9pnw[l] = crss_9p[l] + del_t1p*(q[9][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[9][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[9][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[9][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[9][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[9][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[9][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[9][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[9][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[9][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[9][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[9][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;

             crss_10pnw[l] = crss_10p[l] + del_t1p*(q[10][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[10][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[10][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[10][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[10][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[10][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[10][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[10][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[10][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[10][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[10][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[10][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;

            crss_11pnw[l] = crss_11p[l] + del_t1p*(q[11][0] *(h0p * pow((1.0 - (crss_0p[l]/crss_satp)), hardeIndx))*fabs(gamma_0p[l])
		       + q[11][1] *(h0p * pow((1.0 - (crss_1p[l]/crss_satp)), hardeIndx))*fabs(gamma_1p[l])
		       + q[11][2] *(h0p * pow((1.0 - (crss_2p[l]/crss_satp)), hardeIndx))*fabs(gamma_2p[l])
		       + q[11][3] *(h0p * pow((1.0 - (crss_3p[l]/crss_satp)), hardeIndx))*fabs(gamma_3p[l])
		       + q[11][4] *(h0p * pow((1.0 - (crss_4p[l]/crss_satp)), hardeIndx))*fabs(gamma_4p[l])
		       + q[11][5] *(h0p * pow((1.0 - (crss_5p[l]/crss_satp)), hardeIndx))*fabs(gamma_5p[l])
		       + q[11][6] *(h0p * pow((1.0 - (crss_6p[l]/crss_satp)), hardeIndx))*fabs(gamma_6p[l])
		       + q[11][7] *(h0p * pow((1.0 - (crss_7p[l]/crss_satp)), hardeIndx))*fabs(gamma_7p[l])
		       + q[11][8] *(h0p * pow((1.0 - (crss_8p[l]/crss_satp)), hardeIndx))*fabs(gamma_8p[l])
		       + q[11][9] *(h0p * pow((1.0 - (crss_9p[l]/crss_satp)), hardeIndx))*fabs(gamma_9p[l])
		       + q[11][10]*(h0p * pow((1.0 - (crss_10p[l]/crss_satp)),hardeIndx))*fabs(gamma_10p[l])
		       + q[11][11]*(h0p * pow((1.0 - (crss_11p[l]/crss_satp)),hardeIndx))*fabs(gamma_11p[l])
		       );// + crss0;

       }
      }
    }  
    
    for (i = 0; i < nx; i++){
      for (j = 0; j < ny; j++){
       for (k = 0; k < nz; k++){
           l = k + nz * (j + i  * ny);
           crss_0p[l] = crss_0pnw[l] + crss0p;
           crss_1p[l] = crss_1pnw[l] + crss0p;
           crss_2p[l] = crss_2pnw[l] + crss0p;
           crss_3p[l] = crss_3pnw[l] + crss0p;
           crss_4p[l] = crss_4pnw[l] + crss0p;
           crss_5p[l] = crss_5pnw[l] + crss0p;
           crss_6p[l] = crss_6pnw[l] + crss0p;
           crss_7p[l] = crss_7pnw[l] + crss0p;
           crss_8p[l] = crss_8pnw[l] + crss0p;
           crss_9p[l] = crss_9pnw[l] + crss0p;
           crss_10p[l] = crss_10pnw[l] +  crss0p;
           crss_11p[l] = crss_11pnw[l] + crss0p;
        }
       }
     } 
   
     printf ( "calculate error\n");
            maxerror0 = 0.0;
            maxerror1 = 0.0;
            maxerror2 = 0.0;
            maxerror3 = 0.0;
            maxerror4 = 0.0;
            maxerror5 = 0.0;
            maxerror6 = 0.0;
            maxerror7 = 0.0;
            maxerror8 = 0.0;
            maxerror9 = 0.0;
            maxerror10 = 0.0;
            maxerror11 = 0.0;
        
	    error0 = 0.0;
	    error1 = 0.0;
	    error2 = 0.0;
	    error3 = 0.0;
	    error4 = 0.0;
	    error5 = 0.0;
	    error6 = 0.0;
	    error7 = 0.0;
	    error8 = 0.0;
	    error9 = 0.0;
	    error10 = 0.0;
	    error11 = 0.0;
        
              for (i = 0; i < nx; i++){
                 for (j = 0; j < ny; j++){
                  for (k =0; k < nz; k++){
                   l = k + nz * (j + i * ny); 
                   l = k + nz * (j + i * ny); 
                   error0 = (fabs(rss0[l]) - (crss_0m[l]* (1.0 - dfdphi[l][Re]) + crss_0p[l]*dfdphi[l][Re]));
                   if (error0 > maxerror0)  
                   maxerror0 = error0; 
     
		   error1 = (fabs(rss1[l]) - (crss_1m[l]* (1.0 - dfdphi[l][Re]) + crss_1p[l]*dfdphi[l][Re]));
                   if (error1 > maxerror1)  
                   maxerror1 = error1; 
     
                  error2 = (fabs(rss2[l]) - (crss_2m[l]* (1.0 - dfdphi[l][Re]) + crss_2p[l]*dfdphi[l][Re]));
                   if (error2 > maxerror2)  
                   maxerror2 = error2; 
     
                   error3 = (fabs(rss3[l]) - (crss_3m[l]* (1.0 - dfdphi[l][Re]) + crss_3p[l]*dfdphi[l][Re]));
                   if (error3 > maxerror3)  
                   maxerror3 = error3; 
     
                   error4 = (fabs(rss4[l]) - (crss_4m[l]* (1.0 - dfdphi[l][Re]) + crss_4p[l]*dfdphi[l][Re]));
                   if (error4 > maxerror4)  
                   maxerror4 = error4; 
     
                   error5 = (fabs(rss5[l]) - (crss_5m[l]* (1.0 - dfdphi[l][Re]) + crss_5p[l]*dfdphi[l][Re]));
                   if (error5 > maxerror5)  
                   maxerror5 = error5; 
     
                   error6 = (fabs(rss6[l]) - (crss_6m[l]* (1.0 - dfdphi[l][Re]) + crss_6p[l]*dfdphi[l][Re]));
                   if (error6 > maxerror6)  
                   maxerror6 = error6; 
     
                   error7 = (fabs(rss7[l]) - (crss_7m[l]* (1.0 - dfdphi[l][Re]) + crss_7p[l]*dfdphi[l][Re]));
                   if (error7 > maxerror7)  
                   maxerror7 = error7; 
     
                   error8 = (fabs(rss8[l]) - (crss_8m[l]* (1.0 - dfdphi[l][Re]) + crss_8p[l]*dfdphi[l][Re]));
                   if (error8 > maxerror8)  
                   maxerror8 = error8; 
   
                   error9 = (fabs(rss9[l]) - (crss_9m[l]* (1.0 - dfdphi[l][Re]) + crss_9p[l]*dfdphi[l][Re]));
                   if (error9 > maxerror9)  
                   maxerror9 = error9; 
     
                   error10 = (fabs(rss10[l]) - (crss_10m[l]* (1.0 - dfdphi[l][Re]) + crss_10p[l]*dfdphi[l][Re]));
                   if (error10 > maxerror10)  
                   maxerror10 = error10; 
     
                   error11 = (fabs(rss11[l]) - (crss_11m[l]* (1.0 - dfdphi[l][Re]) + crss_11p[l]*dfdphi[l][Re]));
                   if (error11 > maxerror11)  
                   maxerror11 = error11;  
                }
	   }
       }

     if ((maxerror0 < Tolerance ) && (maxerror1 < Tolerance )
         && (maxerror2 < Tolerance ) && (maxerror3 < Tolerance )
         && (maxerror4 < Tolerance ) && (maxerror5 < Tolerance )
         && (maxerror6 < Tolerance ) && (maxerror7 < Tolerance )
         && (maxerror8 < Tolerance ) && (maxerror9 < Tolerance )
         && (maxerror10 < Tolerance ) && (maxerror11 < Tolerance)
	 ){
         
	 printf ("\n!!!!............Finally............!!!!\n");
         printf(" plastic convergence achieved\n");
         Pflag = 0;
       //  goto label1;
     }
      if (((ncounter % prt)== 0) ||   
         (ncounter == pltime) || (Pflag == 0)) {
   
	 printf("maxerror0=%lE\n", maxerror0);
	 printf("maxerror1=%lE\n", maxerror1);
	 printf("maxerror2=%lE\n", maxerror2);
	 printf("maxerror3=%lE\n", maxerror3);
	 printf("maxerror4=%lE\n", maxerror4);
	 printf("maxerror5=%lE\n", maxerror5);
	 printf("maxerror6=%lE\n", maxerror6);
	 printf("maxerror7=%lE\n", maxerror7);
	 printf("maxerror8=%lE\n", maxerror8);
	 printf("maxerror9=%lE\n", maxerror9);
	 printf("maxerror10=%lE\n", maxerror10);
	 printf("maxerror11=%lE\n", maxerror11);

     }
     
      printf ( "calculate matrix gamma\n");
      for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
        for (k = 0; k < nz; k++){
             l = k + nz * (j + i  * ny);

  	     if (fabs(rss0[l]) > crss_0m[l]){
      //     crss_0[l] = crss_0nw[l];

	      gamma_0[l] = gamma*pow(fabs(rss0[l]/(crss_0m[l])), strain_rste);
	      if (rss0[l] < 0.0)
		gamma_0[l] *= -1.0;
            }

	      else
	      gamma_0[l] = 0.0;



	   if (fabs(rss1[l]) > crss_1m[l]){
        //   crss_1[l] = crss_1nw[l];
	      gamma_1[l] = gamma*pow(fabs(rss1[l]/(crss_1m[l])), strain_rste);
               if (rss1[l] < 0.0)
		gamma_1[l] *= -1.0;
            }

	      else
	      gamma_1[l] = 0.0;



           if (fabs(rss2[l]) > crss_2m[l]){
         //  crss_2[l] = crss_2nw[l];
	      gamma_2[l] = gamma*pow(fabs(rss2[l]/(crss_2m[l])), strain_rste);
             if (rss2[l] < 0.0)
		gamma_2[l] *= -1.0 ;

            }

	      else
	      gamma_2[l] = 0.0;


           if (fabs(rss3[l]) > crss_3m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_3[l] = gamma*pow(fabs(rss3[l]/(crss_3m[l])), strain_rste);
                if (rss3[l] < 0.0)
		gamma_3[l] *= -1.0;

            }

	      else
	      gamma_3[l] = 0.0;

           if (fabs(rss4[l]) > crss_4m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_4[l] = gamma*pow(fabs(rss4[l]/(crss_4m[l])), strain_rste);
                if (rss4[l] < 0.0)
		gamma_4[l] *= -1.0;

            }

	      else
	      gamma_4[l] = 0.0;

            if (fabs(rss5[l]) > crss_5m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_5[l] = gamma*pow(fabs(rss5[l]/(crss_5m[l])), strain_rste);
                if (rss5[l] < 0.0)
		gamma_5[l] *= -1.0;

            }

	      else
	      gamma_5[l] = 0.0;


          if (fabs(rss6[l]) > crss_6m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_6[l] = gamma*pow(fabs(rss6[l]/(crss_6m[l])), strain_rste);
                if (rss6[l] < 0.0)
		gamma_6[l] *= -1.0;

            }

	      else
	      gamma_6[l] = 0.0;


           if (fabs(rss7[l]) > crss_7m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_7[l] = gamma*pow(fabs(rss7[l]/(crss_7m[l])), strain_rste);
                if (rss7[l] < 0.0)
		gamma_7[l] *= -1.0;

            }

	      else
	      gamma_7[l] = 0.0;


        if (fabs(rss8[l]) > crss_8m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_8[l] = gamma*pow(fabs(rss8[l]/(crss_8m[l])), strain_rste);
                if (rss8[l] < 0.0)
		gamma_8[l] *= -1.0;

            }

	      else
	      gamma_8[l] = 0.0;


        if (fabs(rss9[l]) > crss_9m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_9[l] = gamma*pow(fabs(rss9[l]/(crss_9m[l])), strain_rste);
                if (rss9[l] < 0.0)
		gamma_9[l] *= -1.0;

            }

	      else
	      gamma_9[l] = 0.0;


         if (fabs(rss10[l]) > crss_10m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_10[l] = gamma*pow(fabs(rss10[l]/(crss_10m[l])), strain_rste);
                if (rss10[l] < 0.0)
		gamma_10[l] *= -1.0;

            }

	      else
	      gamma_10[l] = 0.0;


          if (fabs(rss11[l]) > crss_11m[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_11[l] = gamma*pow(fabs(rss11[l]/(crss_11m[l])), strain_rste);
                if (rss11[l] < 0.0)
		gamma_11[l] *= -1.0;

            }

	      else
	      gamma_11[l] = 0.0;





        }
      }
    }

    printf ( "calculate precipitate gamma\n");
     for (i = 0; i < nx; i++){
      for (j = 0; j < ny; j++){
       for (k = 0; k < nz; k++){
           l = k + nz * (j + i  * ny);

	   if (fabs(rss0[l]) > crss_0p[l]){
      //     crss_0[l] = crss_0nw[l];
 
	      gamma_0p[l] = gamma*pow(fabs(rss0[l]/(crss_0p[l])), strain_rste);
	      if (rss0[l] < 0.0)
		gamma_0p[l] *= -1.0;       
            }   
 
	      else
	      gamma_0p[l] = 0.0;

           
	     
	   if (fabs(rss1[l]) > crss_1p[l]){
        //   crss_1[l] = crss_1nw[l];
	      gamma_1p[l] = gamma*pow(fabs(rss1[l]/(crss_1p[l])), strain_rste);
               if (rss1[l] < 0.0)
		gamma_1p[l] *= -1.0;  
            }   
 
	      else
	      gamma_1p[l] = 0.0;

     

           if (fabs(rss2[l]) > crss_2p[l]){
         //  crss_2[l] = crss_2nw[l];
	      gamma_2p[l] = gamma*pow(fabs(rss2[l]/(crss_2p[l])), strain_rste);
             if (rss2[l] < 0.0)
		gamma_2p[l] *= -1.0 ; 
               
            }   
 
	      else
	      gamma_2p[l] = 0.0;

     
           if (fabs(rss3[l]) > crss_3p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_3p[l] = gamma*pow(fabs(rss3[l]/(crss_3p[l])), strain_rste);
                if (rss3[l] < 0.0)
		gamma_3p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_3p[l] = 0.0;

           if (fabs(rss4[l]) > crss_4p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_4p[l] = gamma*pow(fabs(rss4[l]/(crss_4p[l])), strain_rste);
                if (rss4[l] < 0.0)
		gamma_4p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_4p[l] = 0.0;

            if (fabs(rss5[l]) > crss_5p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_5p[l] = gamma*pow(fabs(rss5[l]/(crss_5p[l])), strain_rste);
                if (rss5[l] < 0.0)
		gamma_5p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_5p[l] = 0.0;


          if (fabs(rss6[l]) > crss_6p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_6p[l] = gamma*pow(fabs(rss6[l]/(crss_6p[l])), strain_rste);
                if (rss6[l] < 0.0)
		gamma_6p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_6p[l] = 0.0;


           if (fabs(rss7[l]) > crss_7p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_7p[l] = gamma*pow(fabs(rss7[l]/(crss_7p[l])), strain_rste);
                if (rss7[l] < 0.0)
		gamma_7p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_7p[l] = 0.0;


        if (fabs(rss8[l]) > crss_8p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_8p[l] = gamma*pow(fabs(rss8[l]/(crss_8p[l])), strain_rste);
                if (rss8[l] < 0.0)
		gamma_8p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_8p[l] = 0.0;


        if (fabs(rss9[l]) > crss_9p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_9p[l] = gamma*pow(fabs(rss9[l]/(crss_9p[l])), strain_rste);
                if (rss9[l] < 0.0)
		gamma_9p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_9p[l] = 0.0;


         if (fabs(rss10[l]) > crss_10p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_10p[l] = gamma*pow(fabs(rss10[l]/(crss_10p[l])), strain_rste);
                if (rss10[l] < 0.0)
		gamma_10p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_10p[l] = 0.0;


          if (fabs(rss11[l]) > crss_11p[l]){
          // crss_3[l] = crss_3nw[l];
	      gamma_11p[l] = gamma*pow(fabs(rss11[l]/(crss_11p[l])), strain_rste);
                if (rss11[l] < 0.0)
		gamma_11p[l] *= -1.0;  
               
            }   
 
	      else
	      gamma_11p[l] = 0.0;

        }
      }
    }   

       printf ( "calculate plastic strain\n");
       for (i = 0; i < nx; i++){
		for (j = 0; j < ny; j++){
		    for (k = 0; k < nz; k++){
			l = k + nz * (j + i * ny);
                        	
 			plastic0_nw[l] = plastic0[l] + del_t1p   *((gamma_0[l] * sgl[0][0] + gamma_1[l] * sgl[1][0] 
				        + gamma_2[l] * sgl[2][0]  + gamma_3[l] * sgl[3][0]
					+ gamma_4[l] * sgl[4][0]  + gamma_5[l] * sgl[5][0]
                                        + gamma_6[l] * sgl[6][0]  + gamma_7[l] * sgl[7][0]
					+ gamma_8[l] * sgl[8][0]  + gamma_9[l] * sgl[9][0]
                                        + gamma_10[l] * sgl[10][0]+ gamma_11[l] * sgl[11][0]
					) * (1.0 - dfdphi[l][Re]) + (gamma_0p[l] * sgl[0][0] + gamma_1p[l] * sgl[1][0] 
				        + gamma_2p[l] * sgl[2][0]  + gamma_3p[l] * sgl[3][0]
					+ gamma_4p[l] * sgl[4][0]  + gamma_5p[l] * sgl[5][0]
                                        + gamma_6p[l] * sgl[6][0]  + gamma_7p[l] * sgl[7][0]
					+ gamma_8p[l] * sgl[8][0]  + gamma_9p[l] * sgl[9][0]
                                        + gamma_10p[l] * sgl[10][0]+ gamma_11p[l] * sgl[11][0]
					) * dfdphi[l][Re] );

                        plastic1_nw[l] = plastic1[l] + del_t1p   *((gamma_0[l] * sgl[0][1] + gamma_1[l] * sgl[1][1] 
				        + gamma_2[l] * sgl[2][1]  + gamma_3[l] * sgl[3][1]
					+ gamma_4[l] * sgl[4][1]  + gamma_5[l] * sgl[5][1]
                                        + gamma_6[l] * sgl[6][1]  + gamma_7[l] * sgl[7][1]
					+ gamma_8[l] * sgl[8][1]  + gamma_9[l] * sgl[9][1]
                                        + gamma_10[l] * sgl[10][1]+ gamma_11[l] * sgl[11][1]) * (1.0 - dfdphi[l][Re])
					+ (gamma_0p[l] * sgl[0][1] + gamma_1p[l] * sgl[1][1] 
				        + gamma_2p[l] * sgl[2][1]  + gamma_3p[l] * sgl[3][1]
					+ gamma_4p[l] * sgl[4][1]  + gamma_5p[l] * sgl[5][1]
                                        + gamma_6p[l] * sgl[6][1]  + gamma_7p[l] * sgl[7][1]
					+ gamma_8p[l] * sgl[8][1]  + gamma_9p[l] * sgl[9][1]
                                        + gamma_10p[l] * sgl[10][1]+ gamma_11p[l] * sgl[11][1]) * dfdphi[l][Re] 
					);

                        plastic2_nw[l] = plastic2[l] + del_t1p   *((gamma_0[l] * sgl[0][2] + gamma_1[l] * sgl[1][2] 
				        + gamma_2[l] * sgl[2][2]  + gamma_3[l] * sgl[3][2]
                                        + gamma_4[l] * sgl[4][2]  + gamma_5[l] * sgl[5][2]
                                        + gamma_6[l] * sgl[6][2]  + gamma_7[l] * sgl[7][2]
					+ gamma_8[l] * sgl[8][2]  + gamma_9[l] * sgl[9][2]
                                        + gamma_10[l] * sgl[10][2]+ gamma_11[l] * sgl[11][2]) * (1.0 - dfdphi[l][Re])
					+ (gamma_0p[l] * sgl[0][2] + gamma_1p[l] * sgl[1][2] 
				        + gamma_2p[l] * sgl[2][2]  + gamma_3p[l] * sgl[3][2]
                                        + gamma_4p[l] * sgl[4][2]  + gamma_5p[l] * sgl[5][2]
                                        + gamma_6p[l] * sgl[6][2]  + gamma_7p[l] * sgl[7][2]
					+ gamma_8p[l] * sgl[8][2]  + gamma_9p[l] * sgl[9][2]
                                        + gamma_10p[l] * sgl[10][2]+ gamma_11p[l] * sgl[11][2]) * dfdphi[l][Re]
					);

                        plastic3_nw[l] = plastic3[l] + del_t1p   *((gamma_0[l] * sgl[0][3] + gamma_1[l] * sgl[1][3] 
				        + gamma_2[l] * sgl[2][3]  + gamma_3[l] * sgl[3][3]
                                        + gamma_4[l] * sgl[4][3]  + gamma_5[l] * sgl[5][3]
                                        + gamma_6[l] * sgl[6][3]  + gamma_7[l] * sgl[7][3]
					+ gamma_8[l] * sgl[8][3]  + gamma_9[l] * sgl[9][3]
                                        + gamma_10[l] * sgl[10][3]+ gamma_11[l] * sgl[11][3]) * (1.0 - dfdphi[l][Re])
				        + (gamma_0p[l] * sgl[0][3] + gamma_1p[l] * sgl[1][3] 
				        + gamma_2p[l] * sgl[2][3]  + gamma_3p[l] * sgl[3][3]
                                        + gamma_4p[l] * sgl[4][3]  + gamma_5p[l] * sgl[5][3]
                                        + gamma_6p[l] * sgl[6][3]  + gamma_7p[l] * sgl[7][3]
					+ gamma_8p[l] * sgl[8][3]  + gamma_9p[l] * sgl[9][3]
                                        + gamma_10p[l] * sgl[10][3]+ gamma_11p[l] * sgl[11][3]) * dfdphi[l][Re]
					);


                        plastic4_nw[l] = plastic4[l] + del_t1p   *((gamma_0[l] * sgl[0][4] + gamma_1[l] * sgl[1][4] 
				        + gamma_2[l] * sgl[2][4]  + gamma_3[l] * sgl[3][4]
                                        + gamma_4[l] * sgl[4][4]  + gamma_5[l] * sgl[5][4]
                                        + gamma_6[l] * sgl[6][4]  + gamma_7[l] * sgl[7][4]
					+ gamma_8[l] * sgl[8][4]  + gamma_9[l] * sgl[9][4]
                                        + gamma_10[l] * sgl[10][4]+ gamma_11[l] * sgl[11][4]) * (1.0 - dfdphi[l][Re])
					+ (gamma_0p[l] * sgl[0][4] + gamma_1p[l] * sgl[1][4] 
				        + gamma_2p[l] * sgl[2][4]  + gamma_3p[l] * sgl[3][4]
                                        + gamma_4p[l] * sgl[4][4]  + gamma_5p[l] * sgl[5][4]
                                        + gamma_6p[l] * sgl[6][4]  + gamma_7p[l] * sgl[7][4]
					+ gamma_8p[l] * sgl[8][4]  + gamma_9p[l] * sgl[9][4]
                                        + gamma_10p[l] * sgl[10][4]+ gamma_11p[l] * sgl[11][4])* dfdphi[l][Re]
					);


                        plastic5_nw[l] = plastic5[l] + del_t1p   *((gamma_0[l] * sgl[0][5] + gamma_1[l] * sgl[1][5] 
				        + gamma_2[l] * sgl[2][5]  + gamma_3[l] * sgl[3][5]
			                + gamma_4[l] * sgl[4][5]  + gamma_5[l] * sgl[5][5]
                                        + gamma_6[l] * sgl[6][5]  + gamma_7[l] * sgl[7][5]
					+ gamma_8[l] * sgl[8][5]  + gamma_9[l] * sgl[9][5]
                                        + gamma_10[l] * sgl[10][5]+ gamma_11[l] * sgl[11][5]) * (1.0 - dfdphi[l][Re])
                                        + (gamma_0p[l] * sgl[0][5] + gamma_1p[l] * sgl[1][5] 
				        + gamma_2p[l] * sgl[2][5]  + gamma_3p[l] * sgl[3][5]
			                + gamma_4p[l] * sgl[4][5]  + gamma_5p[l] * sgl[5][5]
                                        + gamma_6p[l] * sgl[6][5]  + gamma_7p[l] * sgl[7][5]
					+ gamma_8p[l] * sgl[8][5]  + gamma_9p[l] * sgl[9][5]
                                        + gamma_10p[l] * sgl[10][5]+ gamma_11p[l] * sgl[11][5]) * dfdphi[l][Re]
					);


		    }
		}     
	    }  
     
    
            for (i = 0; i < nx; i++){
		for (j = 0; j < ny; j++){
		    for (k = 0; k < nz; k++){
			l = k + nz * (j + i * ny);
                        	
 			plastic0[l] = plastic0_nw[l]; 
 			plastic1[l] = plastic1_nw[l]; 
 			plastic2[l] = plastic2_nw[l]; 
 			plastic3[l] = plastic3_nw[l]; 
 			plastic4[l] = plastic4_nw[l]; 
 			plastic5[l] = plastic5_nw[l]; 


                     }
		}
	   }  	
          
sprintf (fn1, "pl.%06d", counter + initcounter);
 fp2 = fopen(fn1, "w");
   for(i = 0; i < nx; i++) {
      l = nz/2 + nz*(ny/2 + i * ny);
     fprintf(fp2, "%d\t%lE\n", i, plastic0[l]);
 }
 fclose(fp2);

          	
 

   simulation_time += del_t1p; 
   
   printf("simulation time =%lf\n",simulation_time);
iter = iter + 1;
   if (Pflag==0)
      break; 
    }
 }
// label1:
 //     Calc_uzero_pl();
  //    InhomElast_pl();


    free(rss0);
    free(rss1);
    free(rss2);
    free(rss3);
    free(rss4);
    free(rss5);
    free(rss6);
    free(rss7);
    free(rss8);
    free(rss9);
    free(rss10);
    free(rss11);

	free(crss_0m);
	free(crss_1m);
	free(crss_2m);
	free(crss_3m);
	free(crss_4m);
	free(crss_5m);
	free(crss_6m);
	free(crss_7m);
	free(crss_8m);
	free(crss_9m);
	free(crss_10m);
	free(crss_11m);


        free(crss_0mnw);
	free(crss_1mnw);
	free(crss_2mnw);
	free(crss_3mnw);
	free(crss_4mnw);
	free(crss_5mnw);
	free(crss_6mnw);
	free(crss_7mnw);
	free(crss_8mnw);
	free(crss_9mnw);
	free(crss_10mnw);
	free(crss_11mnw);


        free(gamma_0);
	free(gamma_1);
	free(gamma_2);
	free(gamma_3);
	free(gamma_4);
	free(gamma_5);
	free(gamma_6);
	free(gamma_7);
	free(gamma_8);
	free(gamma_9);
	free(gamma_10);
	free(gamma_11);

        free(crss_0p);
	free(crss_1p);
	free(crss_2p);
	free(crss_3p);
	free(crss_4p);
	free(crss_5p);
	free(crss_6p);
	free(crss_7p);
	free(crss_8p);
	free(crss_9p);
	free(crss_10p);
	free(crss_11p);


        free(crss_0pnw);
	free(crss_1pnw);
	free(crss_2pnw);
	free(crss_3pnw);
	free(crss_4pnw);
	free(crss_5pnw);
	free(crss_6pnw);
	free(crss_7pnw);
	free(crss_8pnw);
	free(crss_9pnw);
	free(crss_10pnw);
	free(crss_11pnw);


        free(gamma_0p);
	free(gamma_1p);
	free(gamma_2p);
	free(gamma_3p);
	free(gamma_4p);
	free(gamma_5p);
	free(gamma_6p);
	free(gamma_7p);
	free(gamma_8p);
	free(gamma_9p);
	free(gamma_10p);
	free(gamma_11p);

        free(plastic0_nw);
        free(plastic1_nw);
        free(plastic2_nw);
        free(plastic3_nw);
        free(plastic4_nw);
        free(plastic5_nw);


}
