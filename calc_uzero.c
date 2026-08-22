#include "binary.h"
void Compute_eigsts_hom(fftw_complex *eigsts00, 
                        fftw_complex *eigsts10, 
                        fftw_complex *eigsts20, 
                        double  *phi, 
                         double Chom11, double Chom12, 
                         double Chom44, double epszero, 
                         int nx, int ny, int nz){

int i,j,k,l;

double eig11, eig22, eig33, hphi, e_temp;
for (i= 0; i < nx ; i++){
  for (j = 0; j < ny; j++){
     for (k = 0; k < nz; k++){
         l = k + nz * (j + i * ny);

          e_temp = phi[l];

         hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp + 10.0);

         eig11 = epszero * hphi;
         eig22 = epszero * hphi;
         eig33 = epszero * hphi;

         eigsts00[l][Re] = (Chom11)*eig11 +
                           (Chom12)*eig22 +
                           (Chom12)*eig33 ;

         eigsts10[l][Re] = (Chom12)*eig11 +
                           (Chom11)*eig22 +
                           (Chom12)*eig33 ;

         eigsts20[l][Re] = (Chom12)*eig11 +
                           (Chom12)*eig22 +
                           (Chom11)*eig33 ;

         eigsts00[l][Im] = 0.0;
         eigsts10[l][Im] = 0.0;
         eigsts20[l][Im] = 0.0;

     }
   }
 }
}

void Initialize_disp(fftw_complex *ux, 
                     fftw_complex *uy,
                     fftw_complex *uz, 
		     int nx, int ny, int nz){
int i,j,k,l;

for (i= 0; i < nx ; i++){
  for (j = 0; j < ny; j++){
     for (k = 0; k < nz; k++){
         l = k + nz * (j + i * ny);
         ux[l][Re] = 0.0;
         uy[l][Re] = 0.0;
         uz[l][Re] = 0.0;

         ux[l][Im] = 0.0;
         uy[l][Im] = 0.0;
         uz[l][Im] = 0.0;


      }
  }
}  
}

void Compute_uzero(int nx, int ny, int nz, 
                   fftw_complex *ux, fftw_complex *uy,
                   fftw_complex *uz, double dkx, double dky,
                   double dkz, fftw_complex *eigsts00, 
                   fftw_complex *eigsts10, 
                   fftw_complex *eigsts20,
                   double Chom11, double Chom12, double Chom44){

int i,j,k,l;
 double  adjomega[6], det_omega, invomega[6];
 double  nk[3];
 double  omega[6];
 fftw_complex   eig[3], fk10, fk20, fk30;


for (i= 0; i < nx ; i++){
     if (i < nx/2) 
        nk[0] = (double) i * dkx;
     else 
        nk[0] = (double)(i-nx) * dkx;
     for (j = 0; j < ny; j++){
        if (j < ny/2) 
           nk[1] = (double) j * dky;
        else 
           nk[1] = (double)(j-ny) * dky;
	 for (k = 0; k < nz; k++){
             if (k < nz/2) 
                nk[2] = (double) k * dkz;
             else 
                nk[2] = (double)(k-nz) * dkz;

                l = k + nz * (j + i * ny);

	      	invomega[0] = (Chom11)*nk[0]*nk[0] + (Chom44)*nk[1]*nk[1] +
                                (Chom44)*nk[2]*nk[2];
                invomega[1] = (Chom44)*nk[0]*nk[0] + (Chom11)*nk[1]*nk[1] +
                                (Chom44)*nk[2]*nk[2];
                invomega[2] = (Chom44)*nk[0]*nk[0] + (Chom44)*nk[1]*nk[1] +
                                (Chom11)*nk[2]*nk[2];
                invomega[3] = ((Chom12) + (Chom44))*nk[1]*nk[2];
                invomega[4] = ((Chom12) + (Chom44))*nk[0]*nk[2];
                invomega[5] = ((Chom12) + (Chom44))*nk[0]*nk[1];

                det_omega =  invomega[0]*(invomega[1]*invomega[2] -
                             invomega[3]*invomega[3])-
                             invomega[5]*(invomega[5]*invomega[2] -
                             invomega[4]*invomega[3])+
                             invomega[4]*(invomega[5]*invomega[3] -
                             invomega[4]*invomega[1]);

                 adjomega[0] = (invomega[1]*invomega[2]-
                               invomega[3]*invomega[3]);
                 adjomega[1] = (invomega[0]*invomega[2]-
                               invomega[4]*invomega[4]);
                 adjomega[2] = (invomega[0]*invomega[1]-
                               invomega[5]*invomega[5]);
                 adjomega[3] =-(invomega[0]*invomega[3]-
                               invomega[4]*invomega[5]);
                 adjomega[4] = (invomega[5]*invomega[3]-
                               invomega[4]*invomega[1]);
                 adjomega[5] =-(invomega[5]*invomega[2]-
                               invomega[4]*invomega[3]);

  if (fabs(det_omega) > 1.0e-06){
     omega[0] = (1.0/det_omega)*adjomega[0];
     omega[1] = (1.0/det_omega)*adjomega[1];
     omega[2] = (1.0/det_omega)*adjomega[2];
     omega[3] = (1.0/det_omega)*adjomega[3];
     omega[4] = (1.0/det_omega)*adjomega[4];
     omega[5] = (1.0/det_omega)*adjomega[5];
  }

  else{
     omega[0] = 0.0;
     omega[1] = 0.0;
     omega[2] = 0.0;
     omega[3] = 0.0;
     omega[4] = 0.0;
     omega[5] = 0.0;
  }

  eig[0][Re] = eigsts00[l][Re]; 
  eig[1][Re] = eigsts10[l][Re]; 
  eig[2][Re] = eigsts20[l][Re]; 

  eig[0][Im] = eigsts00[l][Im]; 
  eig[1][Im] = eigsts10[l][Im]; 
  eig[2][Im] = eigsts20[l][Im]; 
 
  fk10[Re] = eig[0][Re]*nk[0];
  fk20[Re] = eig[1][Re]*nk[1];
  fk30[Re] = eig[2][Re]*nk[2];

  fk10[Im] = eig[0][Im]*nk[0];
  fk20[Im] = eig[1][Im]*nk[1];
  fk30[Im] = eig[2][Im]*nk[2];

  ux[l][Re] = omega[0]*fk10[Im] +
                omega[5]*fk20[Im] +
                omega[4]*fk30[Im] ;  
 
  uy[l][Re] = omega[5]*fk10[Im] +
                omega[1]*fk20[Im] +
                omega[3]*fk30[Im] ;   

  uz[l][Re] = omega[4]*fk10[Im] +
                omega[3]*fk20[Im] +
                omega[2]*fk30[Im] ;   

  ux[l][Im] = -1.0*(omega[0]*fk10[Re] +
                      omega[5]*fk20[Re] +
                      omega[4]*fk30[Re]);   

  uy[l][Im] = -1.0*(omega[5]*fk10[Re] +
                      omega[1]*fk20[Re] +
                      omega[3]*fk30[Re]);   
 
  uz[l][Im] = -1.0*(omega[4]*fk10[Re] +
                      omega[3]*fk20[Re] +
                      omega[2]*fk30[Re]);   
 


     }
   }
 }  
}

void normalize(fftw_complex *x, double sizescale, int nx,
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


void Calc_uzero(){

 FILE *fp;  
int i,j,k,l;

   //  Initialize_disp(ux,uy,uz, 
	//	     nx, ny, nz);

    Compute_eigsts_hom(ux, 
                        uy, 
                        uz, 
                        phi, 
                        Chom11,Chom12, 
                        Chom44,epszero, 
                        nx, ny, nz);
                        


     fftw_execute_dft(p_up, ux, ux);
     fftw_execute_dft(p_up, uy, uy);
     fftw_execute_dft(p_up, uz, uz);
     


     Compute_uzero(nx, ny, nz, 
                   ux, uy,
                   uz, dkx,dky,
                   dkz, ux, 
                   uy, 
                   uz,
                   Chom11, Chom12, Chom44);
       


     fftw_execute_dft(p_dn, ux, ux);
     fftw_execute_dft(p_dn, uy, uy);
     fftw_execute_dft(p_dn, uz, uz);

     normalize(ux, sizescale, nx,
               ny, nz);

     normalize(uy, sizescale, nx,
               ny, nz);

     normalize(uz, sizescale, nx,
               ny, nz);
               
     printf("sizescale=%le\n", sizescale);
     fp = fopen ("disp.txt", "w");
     for (i = 0; i < nx; i++){
     for (k = 0; k < nz; k++){
	    l = k + nz * (ny/2 + i *ny) ;
         fprintf(fp,"%d\t%d\t%lf\t%lf\t%lf\n",i, k,ux[l][Re], uy[l][Re], uz[l][Re] );      
     }
     fprintf(fp,"\n");
     }
     fclose(fp);

}



