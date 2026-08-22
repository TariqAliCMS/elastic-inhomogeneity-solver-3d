#include"binary.h"

int main (void){
 void Get_Input_Spino (char *fnin, char *fnout);
 void initconf();
// void evolve ();
void      Calc_uzero();
 void      InhomElast();

//void Calc_uzero_pl();

//void InhomElast_pl();

//void plastic ();
 char finput[15] = "bin1ary";
 
 char fnin[15], fnout[15];
 
 FILE *fp;
 int i, j,k,l; 
 unsigned FLAG;
 fftw_init_threads();
 if (!(fp = fopen (finput, "r"))) {
  printf ("File:%s could not be opened\n", finput);
  exit (EXIT_FAILURE);
 }
  fscanf (fp, "%s", fnin);
  fscanf (fp, "%s", fnout);
 if (!(fpout = fopen (fnout, "w"))) {
  printf ("File:%s could not be opened\n", fnout);
  exit (EXIT_FAILURE);
 }
  fclose (fp);

 Get_Input_Spino (fnin, fnout);

  comp      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  phi       = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  dfdc      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  //dfdphi    = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  varmobx   = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  varmoby   = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  varmobz   = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  gradphix  = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  gradphiy  = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  gradphiz  = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 

  if (elast_int == 1){
  eigsts00 = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz);
  eigsts10 = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz);
  eigsts20 = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz);
  eigsts30 = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz);
  eigsts40 = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz);
  eigsts50 = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz);
  ux = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  uy = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  uz = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  dfeldphi = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  
  }
  sigma_v[0]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[1]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[2]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[3]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[4]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[5]  = (double*)malloc (sizeof (double) * nx * ny * nz);


  plastic0 = (double*)malloc(sizeof (double) * nx * ny * nz); 
  plastic1 = (double*)malloc(sizeof (double) * nx * ny * nz); 
  plastic2 = (double*)malloc(sizeof (double) * nx * ny * nz); 
  plastic3 = (double*)malloc(sizeof (double) * nx * ny * nz); 
  plastic4 = (double*)malloc(sizeof (double) * nx * ny * nz); 
  plastic5 = (double*)malloc(sizeof (double) * nx * ny * nz); 


  sig_eff = (double*)malloc(sizeof (double) * nx * ny * nz); 
  pl_eff = (double*)malloc(sizeof (double) * nx * ny * nz); 


  nx_half = nx / 2;

 ny_half = ny / 2;
 
 nz_half = nz / 2;

 sizescale = 1.0 / (double) (nx * ny * nz);


 FLAG = FFTW_ESTIMATE;
 
 if(fftw_flag == 1)
 FLAG = FFTW_MEASURE;
 
 if(fftw_flag == 2)
 FLAG = FFTW_PATIENT;
 
 if(fftw_flag == 3)
 FLAG = FFTW_EXHAUSTIVE;

 //fftw_plan_with_nthreads(omp_get_max_threads()); 
// omp_set_num_threads(8); 
 fftw_plan_with_nthreads(6); 
 p_up = fftw_plan_dft_3d (nx, ny, nz, comp, comp, FFTW_FORWARD,
                          FLAG);
 p_dn = fftw_plan_dft_3d (nx, ny, nz, comp, comp, FFTW_BACKWARD,
                          FLAG);

 initconf();

    kappa_phi = 3.0/(2.0*alpha) *(interface_energy*Ln);
    printf("Kappa phi = %lf\n", kappa_phi);
    
    w = 6.0 * alpha * interface_energy / Ln;
    printf("Barrier potential = %lf\n", w);

for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
   for (k = 0; k < nz; k++){
       l = k + nz* (j + i *ny);
       plastic0[l] = 0.0;
       plastic1[l] = 0.0;
       plastic2[l] = 0.0;
       plastic3[l] = 0.0;
       plastic4[l] = 0.0;
       plastic5[l] = 0.0;
       sig_eff[l] = 0.0;
       pl_eff[l] = 0.0;
   }
  }   
}


    sim_time = 0.0;

 //   calc_uzero = 1; 
/* if (flag == 0) {
  Init_Conf_Rand ();
 }
 else
  Init_Conf_File ();
 
 sim_time = 0.0;
 
 count = 0;
*/
 
 //evolve ();
   Calc_uzero();
   InhomElast();

//Calc_uzero_pl();

//InhomElast_pl();
//plastic ();
 fclose (fpout);
 
 fftw_destroy_plan (p_up);
 fftw_destroy_plan (p_dn);
 
 fftw_free (comp);    
 fftw_free (phi);     
 fftw_free (dfdc);    
 //fftw_free (dfdphi);   
 fftw_free (varmobx); 
 fftw_free (varmoby); 
 fftw_free (varmobz); 
 fftw_free (gradphix);
 fftw_free (gradphiy);
 fftw_free (gradphiz);
 if (elast_int == 1){

    fftw_free (dfeldphi);
    fftw_free (ux);
    fftw_free (uy);
    fftw_free (uz);
    fftw_free (eigsts00);
    fftw_free (eigsts10);
    fftw_free (eigsts20);
    fftw_free (eigsts30);
    fftw_free (eigsts40);
    fftw_free (eigsts50);
    }

free(plastic0); 
free(plastic1); 
free(plastic2); 
free(plastic3); 
free(plastic4); 
free(plastic5); 

free(sigma_v[0]);
free(sigma_v[1]);
free(sigma_v[2]);
free(sigma_v[3]);
free(sigma_v[4]);
free(sigma_v[5]);
 

free(sig_eff);
free(pl_eff);


 fftw_cleanup_threads();
 fftw_cleanup();
 return (0);
}
