#include "binary.h"



void Compute_perstr(int nx, int ny, int nz,
                    double dkx, double dky, double dkz, 
                    fftw_complex *unewx,  fftw_complex *unewy,
                    fftw_complex *unewz,  fftw_complex *str_v0, 
                    fftw_complex *str_v1, fftw_complex *str_v2, 
                    fftw_complex *str_v3, fftw_complex *str_v4, 
                    fftw_complex *str_v5){

 int i, j, k, l;
  double  nk[3];
 for (i = 0; i < nx; i++){
      if (i < nx/2) 
         nk[0] = (double) i * dkx;
      else 
         nk[0] = (double)(i - nx) * dkx; 
   
      for (j = 0; j < ny; j++){
          if (j < ny/2) 
             nk[1] = (double) j * dky;
          else 
             nk[1] = (double)(j - ny) * dky;
	      
	      for (k = 0; k < nz; k++){
                  if (k < nz/2) 
                     nk[2] = (double) k * dkz;
                  else 
                     nk[2] = (double)(k - nz) * dkz;

          l = k + nz * (j + i * ny);

	  str_v0[l][Re] = -1.0*unewx[l][Im]*nk[0];
          str_v1[l][Re] = -1.0*unewy[l][Im]*nk[1];
          str_v2[l][Re] = -1.0*unewz[l][Im]*nk[2];
          str_v3[l][Re] = -1.0*(unewy[l][Im]*nk[2] + unewz[l][Im]*nk[1]);
          str_v4[l][Re] = -1.0*(unewx[l][Im]*nk[2] + unewz[l][Im]*nk[0]);
          str_v5[l][Re] = -1.0*(unewx[l][Im]*nk[1] + unewy[l][Im]*nk[0]);

          str_v0[l][Im] =  unewx[l][Re]*nk[0];
          str_v1[l][Im] =  unewy[l][Re]*nk[1];
          str_v2[l][Im] =  unewz[l][Re]*nk[2];
          str_v3[l][Im] =  unewy[l][Re]*nk[2] + unewz[l][Re]*nk[1];
          str_v4[l][Im] =  unewx[l][Re]*nk[2] + unewz[l][Re]*nk[0];
          str_v5[l][Im] =  unewx[l][Re]*nk[1] + unewy[l][Re]*nk[0];


       }
     }
  }  

}


void Compute_ts(double Chom11, double Chom12, 
                double Chom44, double Chet11, 
                double Chet12, double Chet44, 
                fftw_complex *ts0, fftw_complex *ts1,
                fftw_complex *ts2, fftw_complex *ts3,
                fftw_complex *ts4, fftw_complex *ts5,
                fftw_complex *str_v0, fftw_complex *str_v1,
                fftw_complex *str_v2, fftw_complex *str_v3, 
                fftw_complex *str_v4, fftw_complex *str_v5, 
                double *phi, double epszero, 
                double *hom_strain_v, int nx, int ny, int nz){

int i, j, k,l;
double e_temp, hphi, Ct11, Ct12, Ct44, Cin11, Cin12, Cin44, eig11, eig22, eig33;
double temp_v[6];

for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
    for (k = 0; k < nz; k++){
       l = k + nz *  (j + i *ny);
        e_temp = phi[l];
        hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

        Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
        Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);
        Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);
        

        Cin11 = Ct11 - (Chom11);
        Cin12 = Ct12 - (Chom12);
        Cin44 = Ct44 - (Chom44);

        eig11 = (epszero)*hphi;
        eig22 = (epszero)*hphi;
        eig33 = (epszero)*hphi;

        temp_v[0] = str_v0[l][Re];
        temp_v[1] = str_v1[l][Re];
        temp_v[2] = str_v2[l][Re];
        temp_v[3] = str_v3[l][Re];
        temp_v[4] = str_v4[l][Re];
        temp_v[5] = str_v5[l][Re];

  ts0[l][Re] = Ct11*(eig11-(hom_strain_v[0]))-
                 Cin11*temp_v[0]+
                 Ct12*(eig22-(hom_strain_v[1]))-
                 Cin12*temp_v[1]+
                 Ct12*(eig33-(hom_strain_v[2]))-
                 Cin12*temp_v[2];

  ts1[l][Re] = Ct12*(eig11-(hom_strain_v[0]))-
                 Cin12*temp_v[0]+
                 Ct11*(eig22-(hom_strain_v[1]))-
                 Cin11*temp_v[1]+
                 Ct12*(eig33-(hom_strain_v[2]))-
                 Cin12*temp_v[2];

  ts2[l][Re] = Ct12*(eig11-(hom_strain_v[0]))-
                 Cin12*temp_v[0]+
                 Ct12*(eig22-(hom_strain_v[1]))-
                 Cin12*temp_v[1]+
                 Ct11*(eig33-(hom_strain_v[2]))-
                 Cin11*temp_v[2];

  ts3[l][Re] = Ct44*(-1.0*(hom_strain_v[3]))-
                 Cin44*temp_v[3];

  ts4[l][Re] = Ct44*(-1.0*(hom_strain_v[4]))-
                 Cin44*temp_v[4];

  ts5[l][Re] = Ct44*(-1.0*(hom_strain_v[5]))-
                 Cin44*temp_v[5];

  ts0[l][Im] = 0.0;
  ts1[l][Im] = 0.0;
  ts2[l][Im] = 0.0;
  ts3[l][Im] = 0.0;
  ts4[l][Im] = 0.0;
  ts5[l][Im] = 0.0;
    } 
  }

}

}

void Update_disp(int nx, int ny, int nz,
                 double dkx, double dky, double dkz,
                 double Chom11, double Chom12,
                 double Chom44, fftw_complex *ts0,
                 fftw_complex *ts1, fftw_complex *ts2,
                 fftw_complex *ts3, fftw_complex *ts4,
                 fftw_complex *ts5, fftw_complex *unewx,
                 fftw_complex *unewy, fftw_complex *unewz){

  double          omega0, omega1, omega2, omega3, omega4, omega5;
  double          adjomega[6], det_omega, invomega_v[6], n[3];
  fftw_complex    stmp_v[6], fk10, fk20, fk30;

   int i, j, k, l;
   for (i = 0; i < nx; i++){
      if (i < nx/2) 
         n[0] = (double) i * dkx;
      else 
         n[0] = (double)(i - nx) * dkx; 
   
      for (j = 0; j < ny; j++){
          if (j < ny/2) 
             n[1] = (double) j * dky;
          else 
             n[1] = (double)(j - ny) * dky;
	      
	      for (k = 0; k < nz; k++){
                  if (k < nz/2) 
                     n[2] = (double) k * dkz;
                  else 
                     n[2] = (double)(k - nz) * dkz;

          l = k + nz * (j + i * ny);

  invomega_v[0] = Chom11*n[0]*n[0] + Chom44*n[1]*n[1] + Chom44*n[2]*n[2];
  invomega_v[1] = Chom44*n[0]*n[0] + Chom11*n[1]*n[1] + Chom44*n[2]*n[2];
  invomega_v[2] = Chom44*n[0]*n[0] + Chom44*n[1]*n[1] + Chom11*n[2]*n[2];
  invomega_v[3] = (Chom12 + Chom44)*n[2]*n[1];
  invomega_v[4] = (Chom12 + Chom44)*n[2]*n[0];
  invomega_v[5] = (Chom12 + Chom44)*n[0]*n[1];

  det_omega = invomega_v[0]*(invomega_v[1]*invomega_v[2] - 
                             invomega_v[3]*invomega_v[3])-
              invomega_v[5]*(invomega_v[5]*invomega_v[2] -
                             invomega_v[4]*invomega_v[3])+
              invomega_v[4]*(invomega_v[5]*invomega_v[3] -
                             invomega_v[4]*invomega_v[1]);

  adjomega[0] = (invomega_v[1]*invomega_v[2]-
                 invomega_v[3]*invomega_v[3]);
  adjomega[1] = (invomega_v[0]*invomega_v[2]-
                 invomega_v[4]*invomega_v[4]);
  adjomega[2] = (invomega_v[0]*invomega_v[1]-
                 invomega_v[5]*invomega_v[5]);
  adjomega[3] =-(invomega_v[0]*invomega_v[3]-
                 invomega_v[4]*invomega_v[5]);
  adjomega[4] = (invomega_v[5]*invomega_v[3]-
                 invomega_v[4]*invomega_v[1]);
  adjomega[5] =-(invomega_v[5]*invomega_v[2]-
                 invomega_v[4]*invomega_v[3]);


  if (fabs(det_omega) > 1.0e-06){
     omega0 = (1.0/det_omega)*adjomega[0];
     omega1 = (1.0/det_omega)*adjomega[1];
     omega2 = (1.0/det_omega)*adjomega[2];
     omega3 = (1.0/det_omega)*adjomega[3];
     omega4 = (1.0/det_omega)*adjomega[4];
     omega5 = (1.0/det_omega)*adjomega[5];
  } 

  else{
     omega0 = 0.0;
     omega1 = 0.0;
     omega2 = 0.0;
     omega3 = 0.0;
     omega4 = 0.0;
     omega5 = 0.0;
  }

  stmp_v[0][Re] = ts0[l][Re];    
  stmp_v[1][Re] = ts1[l][Re];    
  stmp_v[2][Re] = ts2[l][Re];    
  stmp_v[3][Re] = ts3[l][Re];    
  stmp_v[4][Re] = ts4[l][Re];    
  stmp_v[5][Re] = ts5[l][Re];

  stmp_v[0][Im] = ts0[l][Im];    
  stmp_v[1][Im] = ts1[l][Im];    
  stmp_v[2][Im] = ts2[l][Im];    
  stmp_v[3][Im] = ts3[l][Im];    
  stmp_v[4][Im] = ts4[l][Im];    
  stmp_v[5][Im] = ts5[l][Im];


  fk10[Re] = stmp_v[0][Re] * n[0] + stmp_v[5][Re] * n[1] + stmp_v[4][Re] * n[2];
  fk20[Re] = stmp_v[5][Re] * n[0] + stmp_v[1][Re] * n[1] + stmp_v[3][Re] * n[2];
  fk30[Re] = stmp_v[4][Re] * n[0] + stmp_v[3][Re] * n[1] + stmp_v[2][Re] * n[2];
           
  fk10[Im] = stmp_v[0][Im] * n[0] + stmp_v[5][Im] * n[1] + stmp_v[4][Im] * n[2];
  fk20[Im] = stmp_v[5][Im] * n[0] + stmp_v[1][Im] * n[1] + stmp_v[3][Im] * n[2];
  fk30[Im] = stmp_v[4][Im] * n[0] + stmp_v[3][Im] * n[1] + stmp_v[2][Im] * n[2];

  unewx[l][Re] = (omega0 * fk10[Im] + 
                    omega5 * fk20[Im] +
                    omega4 * fk30[Im]);

  unewy[l][Re] = (omega5 * fk10[Im] + 
                    omega1 * fk20[Im] +
                    omega3 * fk30[Im]);
 
  unewz[l][Re] = (omega4 * fk10[Im] + 
                    omega3 * fk20[Im] +
                    omega2 * fk30[Im]);

  unewx[l][Im] = -1.0*(omega0 * fk10[Re] + 
                         omega5 * fk20[Re] +
                         omega4 * fk30[Re]);

  unewy[l][Im] = -1.0*(omega5 * fk10[Re] + 
                         omega1 * fk20[Re] +
                         omega3 * fk30[Re]);

  unewz[l][Im] = -1.0*(omega4 * fk10[Re] + 
                         omega3 * fk20[Re] +
                         omega2 * fk30[Re]);




          }
      }
  }      
}

void Compute_sq_diff_disp(fftw_complex  *unewx, 
                          fftw_complex  *unewy, 
                          fftw_complex  *unewz, 
                          fftw_complex  *ux, 
                          fftw_complex  *uy,
                          fftw_complex  *uz,
                          double *error,
                          int nx, int ny, int nz){

     int i, j, k, l;
     for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
             l = k + nz *  (j + i *ny);
             error[l] = pow((unewx[l][Re] - ux[l][Re]),2.0) +
                      pow((unewy[l][Re] - uy[l][Re]),2.0) +
                      pow((unewz[l][Re] - uz[l][Re]),2.0);


	 }
        }
      }       
}

void Copy_new_sol(fftw_complex *unewx,
                  fftw_complex *unewy, 
                  fftw_complex *unewz, 
                  fftw_complex *ux, 
                  fftw_complex *uy,
                  fftw_complex *uz,
                  int nx, int ny, int nz){

   int i, j, k, l;
     for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
             l = k + nz *  (j + i *ny);
             ux[l][Re] = unewx[l][Re];
             uy[l][Re] = unewy[l][Re];
             uz[l][Re] = unewz[l][Re];

             ux[l][Im] = unewx[l][Im];
             uy[l][Im] = unewy[l][Im];
             uz[l][Im] = unewz[l][Im];
          }
       }
     } 

}


void normalize1(fftw_complex *x, double sizescale, int nx,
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



void InhomElast(){
  int              i, j, k, l;
  int              converge=1,iter=1, FALSE = 0;
  int              complex_size, double_size;
  double           *Ctotal11, *Ctotal12, *Ctotal44;
  double           *eigsts0, *eigsts1, *eigsts2;
  double           *persts0, *persts1, *persts2;
  double           *persts3, *persts4, *persts5;
  //double           *dummy;
  //double            hom_strain_v[6];
  double           disperror;
  double           Cavg11, Cavg12, Cavg44;
  double           S11, S12, S44;
  double           avgeigsts0, avgeigsts1, avgeigsts2;
  double           avgpersts0, avgpersts1, avgpersts2;
  double           avgpersts3, avgpersts4, avgpersts5;
  double           *sigma_v[6];
  double           *error;
  FILE             *fp1, *fp2, *fp3, *fp4, *fp5;  

  str_v0      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  str_v1      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  str_v2      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  str_v3      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  str_v4      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  str_v5      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 


  unewx      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  unewy      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 
  unewz      = fftw_malloc (sizeof (fftw_complex) * nx * ny * nz); 

  Ctotal11      = (double*)malloc(sizeof (double) * nx * ny * nz); 
  Ctotal12      = (double*)malloc(sizeof (double) * nx * ny * nz); 
  Ctotal44      = (double*)malloc(sizeof (double) * nx * ny * nz); 


  eigsts0  = (double*)malloc(sizeof (double) * nx * ny * nz); 
  eigsts1  = (double*)malloc(sizeof (double) * nx * ny * nz); 
  eigsts2  = (double*)malloc(sizeof (double) * nx * ny * nz); 


  persts0  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts1  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts2  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts3  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts4  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts5  = (double*)malloc (sizeof (double) * nx * ny * nz);

  
  sigma_v[0]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[1]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[2]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[3]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[4]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[5]  = (double*)malloc (sizeof (double) * nx * ny * nz);


  error  = (double*)malloc (sizeof (double) * nx * ny * nz);


   for(i = 0; i < nx; i++){
     for(j = 0; j < ny; j++){
       for(k = 0; k < nz; k++){
          l = k + nz*(j + i * ny);
	str_v0[l][Re]  = 0.0;    
	str_v1[l][Re]  = 0.0;   
	str_v2[l][Re] = 0.0;   
	str_v3[l][Re] = 0.0;   
	str_v4[l][Re] = 0.0;   
	str_v5[l][Re] = 0.0;   
		   
	str_v0[l][Im]  = 0.0;    
	str_v1[l][Im]  = 0.0;   
	str_v2[l][Im] = 0.0;   
	str_v3[l][Im] = 0.0;   
	str_v4[l][Im] = 0.0;   
	str_v5[l][Im] = 0.0;   

	unewx [l][Re]  = 0.0;   
	unewy [l][Re]  = 0.0;   
	unewz [l][Re]  = 0.0;   

	unewx [l][Im]  = 0.0;   
	unewy [l][Im]  = 0.0;   
	unewz [l][Im]  = 0.0;   
	
	Ctotal11 [l]= 0.0;  
	Ctotal12 [l]= 0.0;  
	Ctotal44 [l]= 0.0;  
		   
		   
	eigsts0 [l] = 0.0;
	eigsts1 [l] = 0.0;
	eigsts2 [l] = 0.0;
		   
		   
	persts0[l]  = 0.0;
	persts1[l]  = 0.0;
	persts2[l]  = 0.0;
	persts3[l]  = 0.0;
	persts4[l]  = 0.0;
	persts5[l]  = 0.0;


      sigma_v[0][l] = 0.0;
      sigma_v[1][l] = 0.0;
      sigma_v[2][l] = 0.0;
      sigma_v[3][l] = 0.0;
      sigma_v[4][l] = 0.0;
      sigma_v[5][l] = 0.0;
     
    

      error[l] = 0.0;       


       }
     }       
   }

 
     fftw_execute_dft(p_up, ux, ux);
     fftw_execute_dft(p_up, uy, uy);
     fftw_execute_dft(p_up, uz, uz);

     Compute_perstr(nx, ny, nz,
                dkx, dky, dkz, 
                ux, uy,
                uz, str_v0, 
                str_v1,str_v2, 
                str_v3,str_v4, 
                str_v5);


     fftw_execute_dft(p_dn, str_v0, str_v0);
     fftw_execute_dft(p_dn, str_v1, str_v1);
     fftw_execute_dft(p_dn, str_v2, str_v2);
     fftw_execute_dft(p_dn, str_v3, str_v3);
     fftw_execute_dft(p_dn, str_v4, str_v4);
     fftw_execute_dft(p_dn, str_v5, str_v5);


     fftw_execute_dft(p_dn, ux, ux);
     fftw_execute_dft(p_dn, uy, uy);
     fftw_execute_dft(p_dn, uz, uz);

     normalize1(str_v0, sizescale,nx,ny, nz);
     normalize1(str_v1, sizescale,nx,ny, nz);
     normalize1(str_v2, sizescale,nx,ny, nz);
     normalize1(str_v3, sizescale,nx,ny, nz);
     normalize1(str_v4, sizescale,nx,ny, nz);
     normalize1(str_v5, sizescale,nx,ny, nz);


     normalize1(ux, sizescale,nx,ny, nz);
     normalize1(uy, sizescale,nx,ny, nz);
     normalize1(uz, sizescale,nx,ny, nz);




     while (converge != FALSE){

     

  Compute_ts(Chom11,  Chom12, 
                Chom44, Chet11, 
                Chet12, Chet44, 
                str_v0, str_v1,
                str_v2, str_v3,
                str_v4, str_v5,
                str_v0, str_v1,
                str_v2, str_v3, 
                str_v4, str_v5, 
                phi, epszero, 
                hom_strain_v, nx, ny, nz);


     fftw_execute_dft(p_up, str_v0, str_v0);
     fftw_execute_dft(p_up, str_v1, str_v1);
     fftw_execute_dft(p_up, str_v2, str_v2);
     fftw_execute_dft(p_up, str_v3, str_v3);
     fftw_execute_dft(p_up, str_v4, str_v4);
     fftw_execute_dft(p_up, str_v5, str_v5);

  
     Update_disp(nx, ny, nz,
                 dkx, dky, dkz,
                 Chom11, Chom12,
                 Chom44, str_v0,
                 str_v1, str_v2,
                 str_v3, str_v4,
                 str_v5, unewx,
                 unewy, unewz);

     Compute_perstr(nx, ny, nz,
                dkx, dky, dkz, 
                unewx, unewy,
                unewz, str_v0, 
                str_v1,str_v2, 
                str_v3,str_v4, 
                str_v5);



     fftw_execute_dft(p_dn, unewx, unewx);
     fftw_execute_dft(p_dn, unewy, unewy);
     fftw_execute_dft(p_dn, unewz, unewz);

     fftw_execute_dft(p_dn, str_v0, str_v0);
     fftw_execute_dft(p_dn, str_v1, str_v1);
     fftw_execute_dft(p_dn, str_v2, str_v2);
     fftw_execute_dft(p_dn, str_v3, str_v3);
     fftw_execute_dft(p_dn, str_v4, str_v4);
     fftw_execute_dft(p_dn, str_v5, str_v5);


     normalize1(unewx, sizescale,nx,ny, nz);
     normalize1(unewy, sizescale,nx,ny, nz);
     normalize1(unewz, sizescale,nx,ny, nz);

     normalize1(str_v0, sizescale,nx,ny, nz);
     normalize1(str_v1, sizescale,nx,ny, nz);
     normalize1(str_v2, sizescale,nx,ny, nz);
     normalize1(str_v3, sizescale,nx,ny, nz);
     normalize1(str_v4, sizescale,nx,ny, nz);
     normalize1(str_v5, sizescale,nx,ny, nz);
  
     Compute_sq_diff_disp(unewx, 
                     unewy, 
                     unewz, 
                     ux, 
                     uy,
                     uz,
                     error,
                     nx, ny, nz);
       
     
     disperror = 0.0;
    for(i = 0; i < nx; i++){
     for(j = 0; j < ny; j++){
       for(k = 0; k < nz; k++){
          l = k + nz*(j + i * ny);
	  disperror += error[l];  

       }
     }
    }  
      disperror = sqrt(disperror); 
      printf ("\niter=%d error = %le", iter, disperror);

      if (disperror < Tolerance){
        printf("\nConvergence achieved at %d\n", iter);
        converge = 0;
      }
      
      iter = iter + 1;
     Copy_new_sol(unewx,
                  unewy, 
                  unewz, 
                  ux, 
                  uy,
                  uz,
                   nx, ny, nz);
    }

    

  
  
   for (i = 0; i < nx; i++){
    for (j = 0; j < ny; j++){
     for (k = 0; k < nz; k++){
       
      l = k+nz*(j+i*ny);
            double    e_temp = phi[l];
            double    hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

            double    eig11 = (epszero)*hphi;
            double    eig22 = (epszero)*hphi;
            double    eig33 = (epszero)*hphi;
         
            
      Ctotal11[l]  =  ((Chom11) + (Chet11*(2.0*hphi - 1.0)));
       Ctotal12[l]  =  ((Chom12) + (Chet12*(2.0*hphi - 1.0)));
        
            

     sigma_v[0][l] = Ctotal11[l]*(str_v0[l][Re]+hom_strain_v[0]-eig11)+ 
                      Ctotal12[l]*(str_v1[l][Re]+hom_strain_v[1]-eig22)+
                      Ctotal12[l]*(str_v2[l][Re]+hom_strain_v[2]-eig22);

      sigma_v[1][l] = Ctotal12[l]*(str_v0[l][Re]+hom_strain_v[0]-eig11)+ 
                      Ctotal11[l]*(str_v1[l][Re]+hom_strain_v[1]-eig22)+
                      Ctotal12[l]*(str_v2[l][Re]+hom_strain_v[2]-eig22);

      sigma_v[2][l] = Ctotal12[l]*(str_v0[l][Re]+hom_strain_v[0]-eig11)+ 
                      Ctotal12[l]*(str_v1[l][Re]+hom_strain_v[1]-eig22)+
                      Ctotal11[l]*(str_v2[l][Re]+hom_strain_v[2]-eig22);

        }
    }
   }  

   fp1 = fopen("Sigma.txt","w");
  for (j = 0; j < ny; j++){
           l = nz/2+nz*(j+nx/2*ny);
      fprintf(fp1,"%d\t%lf\t%lf\t%lf\n", j, sigma_v[0][l], sigma_v[1][l], sigma_v[2][l]); 
    } 
   fclose(fp1);



   
 fftw_free(str_v0);
 fftw_free(str_v1);
 fftw_free(str_v2);
 fftw_free(str_v3);
 fftw_free(str_v4);
 fftw_free(str_v5);

 fftw_free(unewx);
 fftw_free(unewy);
 fftw_free(unewz);
  
  free(eigsts0);
  free(eigsts1);
  free(eigsts2);
  free(persts0);
  free(persts1);
  free(persts2);
  free(persts3);
  free(persts4);
  free(persts5);

  free(Ctotal11);
  free(Ctotal12);
  free(Ctotal44);

  free(sigma_v[0]);
  free(sigma_v[1]);
  free(sigma_v[2]);
  free(sigma_v[3]);
  free(sigma_v[4]);
  free(sigma_v[5]);
   
  free(error);

}
