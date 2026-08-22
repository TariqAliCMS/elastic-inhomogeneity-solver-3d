#include"binary.h"

void CreateNuclei (int nx, int ny, int nz, double centx, double centy, double centz, 
		  double ppt_size, fftw_complex *comp, fftw_complex *phi,
		  fftw_complex *dfdc, fftw_complex *dfdphi, double c_beta_eq, double c0){

     int i, j, k, l;

     for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
             l = k + nz * (j + i * ny);
             if ((((double)i - centx)*((double)i - centx) + 
                ((double)j - centy)*((double)j - centy) + 
                ((double)k - centz)*((double)k - centz))  
                <= ((ppt_size)*(ppt_size))){  
                   comp[l][Re]   = (c_beta_eq);
                   comp[l][Im]   = 0.0;
                   phi[l][Re]    = 1.0;
                   phi[l][Im]    = 0.0;
                   dfdphi[l][Re] = phi[l][Re];
                   dfdphi[l][Im] = phi[l][Im];
             }
             else{
                 comp[l][Re]   = (c0);
                 comp[l][Im]   = 0.0;
                 phi[l][Re]    = 0.0;
                 phi[l][Im]    = 0.0;
                 dfdphi[l][Re] = phi[l][Re];
                 dfdphi[l][Im] = phi[l][Im];
              }

         }
       }	 
     }
}


void CreateQuadNuclei(int nx, int ny,int nz, 
                      double ppt_size, fftw_complex *comp, 
                      fftw_complex *phi, fftw_complex *dfdphi,
                      double c_beta_eq, double c0){

int i, j, k, l;

double cx1, cy1, cz1, cx2, cy2, cz2, cx3, cy3, cz3, cx4, cy4, cz4;

for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
    for (k = 0; k < nz; k++){
        l = k + nz * (j + i * ny);

   cx1 = (double)nx/4.0;
   cy1 = (double)ny/4.0;
   cz1 = (double)nz/2.0;
  
   cx2 = (double)(nx)*3.0/4.0;
   cy2 = (double)(ny)*3.0/4.0;
   cz2 = (double)nz*1.0/2.0;
  
   cx3 = (double)nx/4.0;
   cy3 = (double)(ny)*3.0/4.0;
   cz3 = (double)(nz)*1.0/2.0;
  
   cx4 = (double)(nx)*3.0/4.0;
   cy4 = (double)(ny)*1.0/4.0;
   cz4 = (double)(nz)*1.0/2.0;
   

  if ((((double)i - cx1)*((double)i - cx1) + 
        ((double)j - cy1)*((double)j - cy1)+
        ((double)k - cz1)*((double)k - cz1)	
	)  
        <= ((ppt_size)*(ppt_size)))
   {  
        comp[l][Re]   = (c_beta_eq);
        comp[l][Im]   = 0.0;
        phi[l][Re]    = 1.0;
        phi[l][Im]    = 0.0;
        dfdphi[l][Re] = phi[l][Re];
        dfdphi[l][Im] = phi[l][Im];
   }
   else if ((((double)i - cx2)*((double)i - cx2) + 
             ((double)j - cy2)*((double)j - cy2) +
             ((double)k - cz2)*((double)k - cz2)
	     )  
        <= ((ppt_size)*(ppt_size)))
   {  
        comp[l][Re]   = (c_beta_eq);
        comp[l][Im]   = 0.0;
        phi[l][Re]    = 1.0;
        phi[l][Im]    = 0.0;
        dfdphi[l][Re] = phi[l][Re];
        dfdphi[l][Im] = phi[l][Im];
   }
   else if ((((double)i - cx3)*((double)i - cx3) + 
             ((double)j - cy3)*((double)j - cy3) +
             ((double)k - cz3)*((double)k - cz3)
	     )  
        <= ((ppt_size)*(ppt_size)))
   {  
        comp[l][Re]   = (c_beta_eq);
        comp[l][Im]   = 0.0;
        phi[l][Re]    = 1.0;
        phi[l][Im]    = 0.0;
        dfdphi[l][Re] = phi[l][Re];
        dfdphi[l][Im] = phi[l][Im];
   }
   else if ((((double)i - cx4)*((double)i - cx4) + 
             ((double)j - cy4)*((double)j - cy4) +
             ((double)k - cz4)*((double)k - cz4)
	     )  
        <= ((ppt_size)*(ppt_size)))
   {  
        comp[l][Re]   = (c_beta_eq);
        comp[l][Im]   = 0.0;
        phi[l][Re]    = 1.0;
        phi[l][Im]    = 0.0;
        dfdphi[l][Re] = phi[l][Re];
        dfdphi[l][Im] = phi[l][Re];
   }
   else
   {
        comp[l][Re]   = (c0);
        comp[l][Im]   = 0.0;
        phi[l][Re]    = 0.0;
        phi[l][Im]    = 0.0;
        dfdphi[l][Re] = phi[l][Re];
        dfdphi[l][Im] = phi[l][Im];
   }

    } 
  }
}

}









void CreateRandomNuclei (int nx, int ny, int nz, double centx, double centy, double centz, 
		        double rad, fftw_complex *comp, fftw_complex *phi,
		        fftw_complex *dfdc, fftw_complex *dfdphi, double c_beta_eq,
		        double c_alpha_eq,        
			double c0, int* occupancy){

     int i, j, k, l;

     for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
             l = k + nz * (j + i * ny);
             if ((pow((double)(i - centx), 2.0) + 
                  pow((double)(j - centy), 2.0) +
                  pow((double)(k - centz), 2.0)) <= 
                  (pow(2.0*rad,2.0))){

                 if ((pow((double)(i - centx), 2.0) + 
                    pow((double)(j - centy), 2.0) +
                    pow((double)(k - centz), 2.0)) <= 
                    pow(rad,2.0)) {

                    comp[l][Re]   = c_beta_eq;
                    comp[l][Im]   = 0.0;
                    phi[l][Re]    = 1.0;
                    phi[l][Im]    = 0.0;
                    dfdphi[l][Re] = phi[l][Re];
                    dfdphi[l][Im] = phi[l][Im];

                }

                else{
 
                    double length;
                    length = sqrt( pow((double)i - centx, 2.0) +
                             pow((double)j - centy, 2.0) +
                             pow((double)k - centz, 2.0));

                    double ratio; 
                    ratio = (length - rad)/rad;

                    comp[l][Re] = ratio*c0 + (1.0-ratio)*c_alpha_eq;
                    comp[l][Im] = 0.0;
                                                        
                }

                occupancy[l] = 1;

            }

         }
       }
     }

 }


void FindCriticalNUcleus(double f0A, double Vm, double c0, 
                        double c_alpha_eq, double c_beta_eq, 
                        double mu_m, double mu_p, double nu_m, double nu_p, 
                        double epszero, double ppt_size, 
                        double interface_energy, int elast_int){

     double  chem_driving_force, elast_driving_force, crit_nucleus;

     chem_driving_force  = -1.0*((f0A/Vm)*(c0-c_alpha_eq)*(c0-c_alpha_eq)
                          +2.0*(c_beta_eq-c0)*(f0A/Vm)*(c0-c_alpha_eq));
     elast_driving_force = (2.0*(0.5*(mu_p+mu_m))*(1.0 + 0.5*(nu_m + nu_p))*
                          epszero*epszero)/(1.0-0.5*(nu_p+nu_m));

     if (elast_int == 1)
         crit_nucleus = -2.0*interface_energy/
                    (chem_driving_force + elast_driving_force);
     else
         crit_nucleus = -2.0*interface_energy/chem_driving_force;

     ppt_size = 1.1*crit_nucleus;


}


void CheckOverlap(int nx, int ny, int nz, 
                  double centx, double centy, double centz,
                  double rad, int *occupancy, int overlap){

     int i, j, k, l;

     for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
             l = k + nz * (j + i * ny);
             if ((((double)i - centx)*((double)i - centx) + 
                ((double)j - centy)*((double)j - centy) +
                ((double)k - centz)*((double)k - centz))  
                <= ((2.0*rad)*(2.0*rad))){

      	        if (occupancy[l] == 1)
	           overlap = 1;
             }
         }
       }
     }  
}

void initilize_comp_phi(int nx, int ny, int nz, 
                        fftw_complex *comp, fftw_complex *phi, 
                        fftw_complex *dfdphi,
                          double c0){
int i,j,k,l;
 for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
	     l = k + nz * (j + i * ny);
             comp[l][Re]   = c0;	     
             phi[l][Re]    = 0.0;	     
             dfdc[l][Re]   = 0.0;	     
             dfdphi[l][Re] = 0.0;	 

             comp[l][Im]   = 0.0;	     
             phi[l][Im]    = 0.0;	     
             dfdc[l][Im]   = 0.0;	     
             dfdphi[l][Im] = 0.0;	  

         }
       }	 
     }



}



void restart(){


}


void initconf(){
     int i, j, k,l;
     double C11m, C12m, C44m;
     double C11p, C12p, C44p;
     
     void restart();
     void initilize_comp_phi(int nx, int ny, int nz, 
                        fftw_complex *comp, fftw_complex *phi, 
                        fftw_complex *dfdphi,
                          double c0);


     void CreateNuclei (int nx, int ny, int nz, double centx, double centy, double centz, 
		  double ppt_size, fftw_complex *comp, fftw_complex *phi,
		  fftw_complex *dfdc, fftw_complex *dfdphi, double c_beta_eq, double c0);


     void CreateRandomNuclei (int nx, int ny, int nz, double centx, double centy, double centz, 
		        double rad, fftw_complex *comp, fftw_complex *phi,
		        fftw_complex *dfdc, fftw_complex *dfdphi, double c_beta_eq,
		        double c_alpha_eq,        
			double c0, int* occupancy);

     void FindCriticalNUcleus(double f0A, double Vm, double c0, 
                        double c_alpha_eq, double c_beta_eq, 
                        double mu_m, double mu_p, double nu_m, double nu_p, 
                        double epszero, double ppt_size, 
                        double interface_energy, int elast_int);


     void CheckOverlap(int nx, int ny, int nz, 
                  double centx, double centy, double centz,
                  double rad, int *occupancy, int overlap);


 void CreateQuadNuclei(int nx, int ny,int nz, 
                      double ppt_size, fftw_complex *comp, 
                      fftw_complex *phi, fftw_complex *dfdphi,
                      double c_beta_eq, double c0);

       

      float ran1(long *idum);

   
     occupancy = (int*)malloc(sizeof(int)* nx * ny *nz);

     FILE * fp; 

     for (i = 0; i < nx; i++)  
        for (j = 0; j < ny; j++)  
          for (k = 0; k < nz; k++)
	      l = k + nz * (j + i * ny);	  
              occupancy[l] = 0.0;
    
    if (initflag == 1){
       if (create_nuclei == 0){
          double centx, centy, centz;
	  printf("Nondimensional precipitate radius = %lf\n",ppt_size);
	  centx = nx/2;
	  centy = ny/2;
	  centz = nz/2;
          CreateNuclei (nx, ny, nz,  centx, centy, centz, 
		  ppt_size, comp, phi,
		  dfdc, dfdphi, c_beta_eq, c0);
       }  
	 
         else if (create_nuclei == 1){
	          int overlap = 0;
	           FindCriticalNUcleus(f0A,Vm, c0, 
                       c_alpha_eq, c_beta_eq, 
                       mu_m, mu_p, nu_m, nu_p, 
                       epszero, ppt_size, 
                       interface_energy, elast_int);
		  
//                   ppt_size /= dx;

		   printf("Precipitate radius = %lf\n",ppt_size);
                   initilize_comp_phi(nx,ny,nz, comp,phi, 
                                     dfdphi,c0);




                   double vol = (double) nx * ny * nz;
		   printf("vol=%lf\n", vol);
	           double vol_of_particle = (4.0/3.0)*PI*ppt_size*ppt_size*ppt_size;


		   printf("vol_frac=%lf\n", vf);
		   printf("vol_of_part=%lf\n", vol_of_particle);

                   int Nofpart = ceil(vol*vf/vol_of_particle);
                   printf("Number of particles = %d\n", Nofpart);
                   int part = 1;
                   ppt_size = 1.1 * ppt_size;  
                   
		   while (part <= Nofpart){
                         double centx = (double) nx*ran1(&SEED);         
                         double centy = (double) ny*ran1(&SEED);
                         double centz = (double) nz*ran1(&SEED);

                         double rad  = ppt_size;// + ran(&SEED)*mdev;
               //          double mdev = 0.1*ppt_size;
                 //        double rad  = ppt_size + (2.0*ran1(&SEED) - 1.0)*mdev;


                        if ( ((centx - rad) < 0.0) || ((centx + rad) > (nx-1)) ||
                        ((centy - rad) < 0.0) || ((centy + rad) > (ny-1)) ||
                        ((centz - rad) < 0.0) || ((centz + rad) > (nz-1)) )
                        continue;
                        CheckOverlap(nx,ny,nz, 
                                    centx, centy, centz,
                                    rad, occupancy, overlap);
                        printf("overlap = %d\n", overlap); 
                        if (overlap == 0){
		           CreateRandomNuclei (nx,ny,nz, centx, centy, centz,
                                              rad, comp, phi,
                                              dfdc, dfdphi,c_beta_eq,
                                              c_alpha_eq,
                                              c0,occupancy);
			}
			else{
			    continue;
			}
                        part++;
			printf("part=%d\n", part);
		 }	
	    
	    }

          
       else  if (create_nuclei == 2){
                     double centx, centy, centz;

                     centx = nx/2;
                     centy = ny/2;
                     centz = nz/2;	    
	 	     FindCriticalNUcleus(f0A,Vm, c0,
                                         c_alpha_eq, c_beta_eq,
                                         mu_m, mu_p, nu_m, nu_p,
                                         epszero, ppt_size,
                                         interface_energy, elast_int);

	    
		     printf("precipitate radius = %lf\n",ppt_size);
                 
		     CreateNuclei (nx, ny, nz,  centx, centy, centz,
                                  ppt_size, comp, phi,
                                  dfdc, dfdphi, c_beta_eq, c0);
	    }
    
      }
      else if (initflag == 2){
	      printf("quad nuclei\n");
             CreateQuadNuclei(nx, ny,nz, 
                             ppt_size, comp, 
                             phi, dfdphi,
                             c_beta_eq, c0);


 

     }
    
  //  if (initflag == 0)
    else 
         restart(); 

      fp = fopen("profile.in", "w");
      for (i = 0; i < nx; i++){
         for (j = 0; j < ny; j++){
//	    for (k = 0; k < nz; k++){
	        l = nz/2 + nz * (j + i *ny);
                fprintf(fp, "%d\t%d\t%lf\t%lf\n", i,j,comp[l][Re], phi[l][Re]); 
	   // } 
	 } 
	 fprintf(fp, "\n");
      
      }
      fclose(fp);





  for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 6; n++) {
       Cp[m][n] = 0.0;
       Cm[m][n] = 0.0;
     }
   }

   if (mu_m == mu_p && nu_m == nu_p && Az_m == Az_p)
       inhom = 0;
   else
       inhom = 1;

   C11m = mu_m*(2.0*(2.0 + Az_m)/(1.0 + Az_m) -
 	       (1.0 - 4.0*nu_m)/(1.0-2.0*nu_m));
   C12m = mu_m*(2.0*(Az_m/(1.0 + Az_m)) -
               (1.0 - 4.0*nu_m)/(1.0 - 2.0*nu_m));
   C44m = mu_m*(2.0*Az_m/(1.0 + Az_m));

   C11p = mu_p*(2.0*(2.0 + Az_p)/(1.0 + Az_p) -
 	      (1.0 - 4.0*nu_p)/(1.0 - 2.0 * nu_p));
   C12p = mu_p*(2.0*(Az_p/(1.0 + Az_p)) -
	      (1.0 - 4.0*nu_p)/(1.0 - 2.0 * nu_p));
   C44p = mu_p*(2.0*Az_p/(1.0 + Az_p));

   printf("c11m=%le\t c12m=%le\t c44m=%le\n", C11m, C12m, C44m);
   printf("c11p=%le\t c12p=%le\t c44p=%le\n", C11p, C12p, C44p);

   Chom11 = 0.5*(C11p + C11m);    
   Chom12 = 0.5*(C12p + C12m);    
   Chom44 = 0.5*(C44p + C44m);    

   Chet11 = 0.5*(C11p - C11m);    
   Chet12 = 0.5*(C12p - C12m);    
   Chet44 = 0.5*(C44p - C44m);

   dkx = 2.0 * PI / ((double) nx * dx);
   dky = 2.0 * PI / ((double) ny * dy);
   dkz = 2.0 * PI / ((double) nz * dz);

//   sizescale = 1.0/(double)(nx*ny*nz);

free (occupancy);
}
