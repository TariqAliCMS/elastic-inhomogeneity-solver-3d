#include "binary.h"

void computegradphi(double dkx, double dky, double dkz,
		    int nx, int ny, int nz,
		    fftw_complex *phi, fftw_complex *gradphix,
		    fftw_complex *gradphiy, fftw_complex *gradphiz){

int i, j,k,l;
double kspace[3];
for (i = 0; i < nx; i++){
    if (i < nx/2)
       kspace[0] = (double) i * dkx;
    else
       kspace[0] = (double) (i - nx) * dkx;
  for (j = 0; j < ny; j++){
	 if (j < ny/2)
       kspace[1] = (double) j * dky;
    else
       kspace[1] = (double) (j - ny) * dky;
  
    for (k = 0; k < nz; k++){
       if (k < nz/2)
          kspace[2] = (double) k * dkz;
       else
          kspace[2] = (double) (k - nz) * dkz;

       l = k + nz * (j + i * ny);

       gradphix[l][Re] = -1.0*kspace[0]*phi[l][Im];  
       gradphix[l][Im] = kspace[0]*phi[l][Re];  
       gradphiy[l][Re] = -1.0*kspace[1]*phi[l][Im];  
       gradphiy[l][Im] = kspace[1]*phi[l][Re];  
       gradphiz[l][Re] = -1.0*kspace[2]*phi[l][Im];  
       gradphiz[l][Im] = kspace[2]*phi[l][Re];  

       
     }
   }  
 }
}

void computeforce(fftw_complex *comp, 
		 fftw_complex *dfdphi,
		 fftw_complex *gradphix, 
		 fftw_complex *gradphiy,
		 fftw_complex *gradphiz, 
		 double f0AVminv, double f0BVminv, 
		 double c_beta_eq, double c_alpha_eq, 
		 double diffusivity, double w, int nx,
		 int ny, int nz){

      double  interp_phi, interp_prime, g_prime;
      double  ctemp, etemp;
      double  f_alpha, f_beta, mubar;
      double  A_by_B, B_by_A;
      double  calpha, cbeta;
      int i,j,k,l;
      A_by_B = (f0AVminv)/(f0BVminv);
      B_by_A = (f0BVminv)/(f0AVminv);
   
      for (i = 0; i < nx; i++){
        for (j= 0; j < ny; j++){
          for (k = 0; k < nz; k++){
              l = k + nz * (j + i * ny); 		
	      ctemp  = comp[l][Re];
	      etemp  = dfdphi[l][Re];
	   
	      interp_phi   = etemp * etemp * etemp * 
			     (6.0 * etemp * etemp - 15.0 * etemp + 10.0);
	      interp_prime = 30.0 * etemp * etemp * pow((1.0 - etemp), 2.0);  
	      g_prime      = 2.0 * etemp * (1.0 - etemp) * (1.0 - 2.0 * etemp);

	      calpha       = (ctemp - interp_phi * 
			     ((c_beta_eq) - (c_alpha_eq) * A_by_B))/
			     (interp_phi*A_by_B + (1.0-interp_phi));

	      cbeta        = (ctemp + (1.0 - interp_phi) * 
			     (B_by_A * (c_beta_eq) - (c_alpha_eq)))/
			     (interp_phi + B_by_A*(1.0 - interp_phi));

	      comp[l][Re]  = calpha*(1.0 - interp_phi) + 
			       cbeta*interp_phi; 
	      comp[l][Im]  = 0.0;

	      f_alpha      = (f0AVminv)*(calpha - (c_alpha_eq))* 
			     (calpha - (c_alpha_eq));
	      f_beta       = (f0BVminv)*(cbeta - (c_beta_eq))* 
			     (cbeta - (c_beta_eq));
	   
	      gradphix[l][Re] = (diffusivity)*interp_prime* 
				  (calpha - cbeta) * gradphix[l][Re];
	      gradphix[l][Im] = (diffusivity)*interp_prime* 
				  (calpha - cbeta) * gradphix[l][Im];
	      gradphiy[l][Re] = (diffusivity)*interp_prime* 
				  (calpha - cbeta) * gradphiy[l][Re];
	      gradphiy[l][Im] = (diffusivity)*interp_prime* 
				  (calpha - cbeta) * gradphiy[l][Im];
	      gradphiz[l][Re] = (diffusivity)*interp_prime* 
				  (calpha - cbeta) * gradphiz[l][Re];
	      gradphiz[l][Im] = (diffusivity)*interp_prime* 
				  (calpha - cbeta) * gradphiz[l][Im];
	   
	    //  mubar = 2.0 * (f0BVminv) * (cbeta - (c_beta_eq));
	      mubar = 2.0 * (f0BVminv) * (calpha - (c_alpha_eq));

	      dfdphi[l][Re] = interp_prime*(f_beta - f_alpha + 
			       (calpha - cbeta)*mubar) + 
			       (w)*g_prime; 

	      dfdphi[l][Im] = 0.0;
           }
        }
    }
}

void Update_comp_phi(fftw_complex  *comp, 
                     fftw_complex  *phi, 
                     fftw_complex  *dfdphi,
                     fftw_complex  *dfeldphi, 
                     fftw_complex  *gradphix,
                     fftw_complex  *gradphiy, 
                     fftw_complex  *gradphiz, double dkx, 
                     double dky, double dkz, double dt,
                     double diffusivity, double kappa_phi, 
                     double relax_coeff, int elast_int, 
                     int nx, int ny, int nz){

      int i, j,k,l;
      double kspace[3];
      double kpow2, lhs, lhse;
      fftw_complex  rhs, rhse; 
      for (i = 0; i < nx; i++){
          if (i < nx/2)
          kspace[0] = (double) i * dkx;
          else
          kspace[0] = (double) (i - nx) * dkx;
          for (j = 0; j < ny; j++){
              if (j < ny/2)
                 kspace[1] = (double) j * dky;
              else
                 kspace[1] = (double) (j - ny) * dky;

              for (k = 0; k < nz; k++){
                  if (k < nz/2)
                     kspace[2] = (double) k * dkz;
                  else
                     kspace[2] = (double) (k - nz) * dkz;

	      l = k + nz * (j + i * ny);
	      kpow2 = kspace[0]*kspace[0] + kspace[1]*kspace[1] + kspace[2]*kspace[2];

	      lhs = 1.0 + (diffusivity)*kpow2*(dt);   

	      rhs[Re] = comp[l][Re] + (dt)*(-1.0*(kspace[0]*gradphix[l][Im] +
						kspace[1]*gradphiy[l][Im] +
						kspace[2]*gradphiz[l][Im]));

	      rhs[Im] = comp[l][Im] + (dt)*(kspace[0]*gradphix[l][Re] +
					  kspace[1]*gradphiy[l][Re] + 
					  kspace[2]*gradphiz[l][Re]);

	      comp[l][Re] = rhs[Re]/lhs; 
	      comp[l][Im] = rhs[Im]/lhs;
	  
	      lhse = 1.0 + 2.0*(relax_coeff)*(kappa_phi)*kpow2*(dt);

	      if ((elast_int) == 1 ){

		 rhse[Re]  = phi[l][Re] - (relax_coeff)*(dt)*
			   (dfdphi[l][Re] + dfeldphi[l][Re]);
		 rhse[Im]  = phi[l][Im] - (relax_coeff)*(dt)*
			  (dfdphi[l][Im] + dfeldphi[l][Im]);

	      }
	      else{

		  rhse[Re]  = phi[l][Re] - (relax_coeff)*(dt)*
			   (dfdphi[l][Re]);
		  rhse[Im]  = phi[l][Im] - (relax_coeff)*(dt)*
			   (dfdphi[l][Im]);

	     }

	     phi[l][Re] = rhse[Re]/lhse;
	     phi[l][Im] = rhse[Im]/lhse;

	     dfdphi[l][Re] = phi[l][Re];
	     dfdphi[l][Im] = phi[l][Im];    
		     


              }
	  }   
      }

}

void Normalize_elast(fftw_complex *x, double sizescale, int nx,
                          int ny, int nz){

int i,j,k,l;
      for (i = 0; i < nx; i++){
        for (j= 0; j < ny; j++){
          for (k = 0; k < nz; k++){
              l = k + nz * (j + i * ny);
           x[l][Re] = (x[l][Re] * (sizescale));
           x[l][Im] = (x[l][Im] * (sizescale));
           }
	}
      } 	

}	



void Normalize(fftw_complex *x, double sizescale, int nx,
               int ny, int nz){
int i,j,k,l;
      for (i = 0; i < nx; i++){
        for (j= 0; j < ny; j++){
          for (k = 0; k < nz; k++){
              l = k + nz * (j + i * ny);
              x[l][Re] *=  (sizescale);
              x[l][Im] *=  (sizescale);
          }
	}
      }	
  }

 void SaveRealdata(double *temp, fftw_complex *x, int nx,
                         int ny, int nz){
    int i, j, k, l; 
 
      for (i = 0; i < nx; i++){
        for (j= 0; j < ny; j++){
          for (k = 0; k < nz; k++){
              l = k + nz * (j + i * ny);
              temp[l] =  x[l][Re];
          }
        }
      }
 }
 
void Find_err_matrix(double *temp, fftw_complex *comp, 
                                int nx, int ny, int nz){
  int i, j,k,l;
     for (i = 0; i < nx; i++){
        for (j= 0; j < ny; j++){
          for (k = 0; k < nz; k++){
              l = k + nz * (j + i * ny);
              temp[l] = fabs(comp[l][Re] - temp[l]);
          }
	}  
    } 
}   
 


void evolve (){

  void      Output_Conf (int steps);
  void      Calc_uzero();
  void      InhomElast();
  void      HomElast();

  void      Calc_uzero_pl();
  void      InhomElast_pl();
  void plastic ();
  
  int       loop_condition;
  double    maxerror;
  double    f0AVminv, f0BVminv;	
  double    S11, S12, S44; 
  int i, j, k,l;
  double* temp = (double*)malloc(sizeof(double)*nx * ny * nz);
  f0AVminv = f0A * (1.0/Vm) ;
  f0BVminv = f0B * (1.0/Vm) ;


  if (inhom == 0){
    S11 = ((Chom11)+(Chom12))/((Chom11)*(Chom11) + (Chom11)*(Chom12) -
          2.0*(Chom12)*(Chom12));
    S12 = (-1.0*(Chom12))/((Chom11)*(Chom11) + (Chom11)*(Chom12) -
          2.0*(Chom12)*(Chom12));
    S44 = 1.0/(Chom44);
  }

  for (i= 0; i < nx; i++){
   for (j= 0; j < ny; j++){
     for (k= 0; k < nz; k++){
         l = k + nz * (j + i * ny);
          gradphix[l][Re] = 0.0;  
          gradphix[l][Im] = 0.0;
          gradphiy[l][Re] = 0.0;  
          gradphiy[l][Im] = 0.0;
          gradphiz[l][Re] = 0.0;  
          gradphiz[l][Im] = 0.0;
	  temp[l] = 0.0;
     }
    }     
  }




fftw_execute_dft(p_up, phi, phi);
  iteration = 1;
  loop_condition = 1;
  for (count = initcount; count <= num_steps; count++) {
  
    if (((count % t_prof1)==0 && count <= numsteps_prof1) ||
        ((count % t_prof2)==0 && count  > numsteps_prof1) ||  
         (count == num_steps) || 
         (loop_condition == 0)) {

      printf ("total_time=%le\n", sim_time);
      printf ("writing configuration to file!\n");

      Output_Conf(count);

    }
 
    if (count > num_steps || loop_condition == 0)
      break;
   
    printf("Iteration No: %d\n",iteration);

    
  //Finding elastic driving force in real space
    if (elast_int == 1 && count >= time_elast ){

      if (inhom == 1 ){
        if (count == initcount)
         // Calc_uzero_pl();
         // InhomElast_pl(); 
       
          Calc_uzero();
          InhomElast(); 
         //  plastic();
      }
      else 
          HomElast();
      
    }



computegradphi(dkx, dky, dkz,
               nx, ny, nz,
               phi, gradphix,
               gradphiy, gradphiz);

fftw_execute_dft(p_dn, gradphix, gradphix);
fftw_execute_dft(p_dn, gradphiy, gradphiy);
fftw_execute_dft(p_dn, gradphiz, gradphiz);

Normalize(gradphix, sizescale, nx, ny, nz);
Normalize(gradphiy, sizescale, nx, ny, nz);
Normalize(gradphiz, sizescale, nx, ny, nz);

computeforce(comp, dfdphi,
		 gradphix, 
		 gradphiy,
		 gradphiz, 
		 f0AVminv, f0BVminv, 
		 c_beta_eq, c_alpha_eq, 
		 diffusivity, w, nx,
		 ny, nz);

fftw_execute_dft(p_up, gradphix, gradphix);
fftw_execute_dft(p_up, gradphiy, gradphiy);
fftw_execute_dft(p_up, gradphiz, gradphiz);

fftw_execute_dft(p_up, comp, comp);
fftw_execute_dft(p_up, dfdphi, dfdphi);


 if (elast_int == 1 && count > time_elast)
    
    fftw_execute_dft(p_up, dfeldphi, dfeldphi);


    Update_comp_phi(comp, 
                     phi, 
                     dfdphi,
                     dfeldphi, 
                     gradphix,
                     gradphiy, 
                     gradphiz, dkx, 
                     dky, dkz, dt,
                     diffusivity, kappa_phi, 
                     relax_coeff, elast_int, 
                     nx, ny, nz);


fftw_execute_dft(p_dn, comp, comp);
//fftw_execute_dft(p_dn, phi, phi);
fftw_execute_dft(p_dn, dfdphi, dfdphi);


Normalize(comp, sizescale, nx, ny, nz);
//Normalize(phi, sizescale, nx, ny, nz);
Normalize(dfdphi, sizescale, nx, ny, nz);

 

/*Find_err_matrix(temp, comp, nx, ny, nz);
if(maxerror <= Tolerance){

      printf("Microstructure converged\n");

      loop_condition = 0;    
}*/



sim_time = sim_time + dt;

//SaveRealdata(temp, comp, nx, ny, nz);

iteration = iteration + 1;

  }

free(temp);
}
