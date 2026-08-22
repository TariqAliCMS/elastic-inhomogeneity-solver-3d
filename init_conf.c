#include"binary.h"

void initconf(){
     int i, j, k,l;
   
     
 
    
       if (initflag == 1){
        
        double out_val = 0.0;
	double in_val = 1.0;
	double delta = 3*dx;
       
       
       for (i = 0; i < nx; i++){
 		for (j = 0; j < ny; j++){
  			for (k = 0; k < nz; k++){
      				l = k + nz * (j + i * ny);
      				double x = (i - nx/2)*dx;
      				double y = (j - ny/2)*dy;
      				double z = (k - nz/2)*dz;
      				double mod_r = sqrt(x*x + y*y + z*z);
                /*
   
        		if (mod_r <= ppt_size - delta/2.0)
           			phi[l] = in_val;
         		if ((mod_r > (ppt_size - delta/2.0)) && (mod_r < (ppt_size + delta/2.0) )) 	
	   			phi[l] = out_val + 0.5*(in_val - out_val)*(1.0 + cos(PI*((mod_r - ppt_size + delta/2.0)/(delta))));	
         		if (mod_r >= (ppt_size + delta/2.0)) 
            			phi[l] = out_val;*/
            			
            			 phi[l] = 0.5*(in_val - out_val)*(tanh((PI*(ppt_size - mod_r))/delta) + 1.0) + out_val; 		 

  			}	
 		}
	}  

}  
	 
        

     



  for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 6; n++) {
       Cp[m][n] = 0.0;
       Cm[m][n] = 0.0;
     }
   }

 /*  if (mu_m == mu_p && nu_m == nu_p && Az_m == Az_p)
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
   C44p = mu_p*(2.0*Az_p/(1.0 + Az_p));*/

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
   
    FILE *fp;
   fp = fopen("init.txt", "w");
    for (j = 0; j < ny; j++){
               l = nz/2 + nz * (j + nx/2 * ny);
      fprintf(fp,"%d\t%lf\n", j, phi[l]);

//   sizescale = 1.0/(double)(nx*ny*nz);
}
free (occupancy);
}
