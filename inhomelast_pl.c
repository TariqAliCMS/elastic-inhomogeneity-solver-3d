#include "binary.h"

void Compute_Ctotal_pl(fftw_complex *dfdphi, int nx, int ny, int nz, 
                    double *Ctotal, double Chom11, 
                    double Chet11, double dx, double dy, double dz){
 int i, j, k, l;
 double hphi, e_temp;
 for (i = 0; i < nx; i++){
   for (j = 0; j < ny; j++){
      for (k = 0; k < nz; k++){
          l = k + nz * (j + i * ny);
	  e_temp = dfdphi[l][Re];

          hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

          Ctotal[l]  =  ((Chom11) + (Chet11*(2.0*hphi - 1.0)))*dx*dy*dz;
      }
   }
 
 }
}

/*void Compute_Sij(double Cavg11, double Cavg12, double Cavg44,
                 double S11, double S12, double S44){
  S11 = ((Cavg11) + (Cavg12))/((Cavg11)*(Cavg11) + (Cavg11)*(Cavg12)-
           2.0*(Cavg12)*(Cavg12));
  S12 = (-1.0*(Cavg12))/((Cavg11)*(Cavg11) + (Cavg11)*(Cavg12) -
          2.0*(Cavg12)*(Cavg12));
  S44 = 1.0/(Cavg44);

}*/

void Compute_perstr_pl(int nx, int ny, int nz,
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

void Compute_eigsts0_pl(double Chom11, double Chom12,
                     double Chet11, double Chet12,
                     fftw_complex *dfdphi, double *eigsts,
		     double *plastic0, double *plastic1,
		     double *plastic2,
                     double epszero, int nx, int ny, int nz, 
                     double dx, double dy, double dz){

	double e_temp, hphi, Ct11, Ct12, eig11, eig22, eig33;
	double pl_temp1, pl_temp2, pl_temp3;
        int i, j, k, l;
        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                e_temp = dfdphi[l][Re];
		pl_temp1 = plastic0[l];
		pl_temp2 = plastic1[l];
		pl_temp3 = plastic2[l];

                hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

                Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
                Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

                eig11 = ((epszero)*hphi )*dx*dy*dz+ pl_temp1;
                eig22 = ((epszero)*hphi )*dx*dy*dz+ pl_temp2;
                eig33 = ((epszero)*hphi )*dx*dy*dz+ pl_temp3;

                eigsts[l] = Ct11*eig11 + 
                              Ct12*eig22 +
                              Ct12*eig33 ;

	    }
	  }
	} 

}

void Compute_eigsts1_pl(double Chom11, double Chom12,
                     double Chet11, double Chet12,
                     fftw_complex *dfdphi, double *eigsts,
                     double *plastic0, double *plastic1,
		     double *plastic2,
		     double epszero, int nx, int ny, int nz, 
                     double dx, double dy, double dz){

	double e_temp, hphi, Ct11, Ct12, eig11, eig22, eig33;
	double pl_temp1, pl_temp2, pl_temp3;
       	int i, j, k, l;
        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                e_temp = dfdphi[l][Re];
               
	       	pl_temp1 = plastic0[l];
		pl_temp2 = plastic1[l];
		pl_temp3 = plastic2[l];
		
		hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

                Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
                Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

                eig11 = ((epszero)*hphi )*dx*dy*dz+ pl_temp1;
                eig22 = ((epszero)*hphi )*dx*dy*dz+ pl_temp2;
                eig33 = ((epszero)*hphi )*dx*dy*dz+ pl_temp3;

                eigsts[l] = Ct12*eig11 + 
                              Ct11*eig22 +
                              Ct12*eig33 ;

	    }
	  }
	} 

}

void Compute_eigsts2_pl(double Chom11, double Chom12,
                     double Chet11, double Chet12,
                     fftw_complex *dfdphi, double *eigsts,
                     double *plastic0, double *plastic1,
		     double *plastic2,
		     double epszero, int nx, int ny, int nz, 
                     double dx, double dy, double dz){

	double e_temp, hphi, Ct11, Ct12, eig11, eig22, eig33;
	double pl_temp1, pl_temp2, pl_temp3;
       	int i, j, k, l;
        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                e_temp = dfdphi[l][Re];
        	pl_temp1 = plastic0[l];
		pl_temp2 = plastic1[l];
		pl_temp3 = plastic2[l];
		hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

                Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
                Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

                eig11 = ((epszero)*hphi + pl_temp1)*dx*dy*dz;
                eig22 = ((epszero)*hphi + pl_temp2)*dx*dy*dz;
                eig33 = ((epszero)*hphi + pl_temp3)*dx*dy*dz;

                eigsts[l] = Ct12*eig11 + 
                              Ct12*eig22 +
                              Ct11*eig33 ;

	    }
	  }
	} 
}

void Compute_eigsts3_pl(double Chom44,
                     double Chet44,
                     fftw_complex *dfdphi, double *eigsts,
                     double *plastic3,
		     int nx, int ny, int nz, 
                     double dx, double dy, double dz){

	double e_temp, hphi, Ct44, Ct12, eig23;
	double pl_temp4;
       	int i, j, k, l;
        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                e_temp = dfdphi[l][Re];
        	pl_temp4 = plastic3[l];
		hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

                Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

                eig23 = ((0.0)*hphi )*dx*dy*dz+ pl_temp4;

                eigsts[l] = 2.0*Ct44*eig23 ;

	    }
	  }
	} 
}

void Compute_eigsts4_pl(double Chom44,
                     double Chet44,
                     fftw_complex *dfdphi, double *eigsts,
                     double *plastic4,
		     int nx, int ny, int nz, 
                     double dx, double dy, double dz){

	double e_temp, hphi, Ct44, Ct13, eig13;
	double pl_temp5;
       	int i, j, k, l;
        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                e_temp = dfdphi[l][Re];
        	pl_temp5 = plastic4[l];
		hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

                Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

                eig13 = ((0.0)*hphi + pl_temp5)*dx*dy*dz;

                eigsts[l] = 2.0*Ct44*eig13 ;

	    }
	  }
	} 
}

void Compute_eigsts5_pl(double Chom44,
                     double Chet44,
                     fftw_complex *dfdphi, double *eigsts,
                     double *plastic5,
		     int nx, int ny, int nz, 
                     double dx, double dy, double dz){

	double e_temp, hphi, Ct44, Ct12, eig12;
	double pl_temp6;
       	int i, j, k, l;
        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                e_temp = dfdphi[l][Re];
        	pl_temp6 = plastic5[l];
		hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

                Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

                eig12 = ((0.0)*hphi + pl_temp6)*dx*dy*dz;

                eigsts[l] = 2.0*Ct44*eig12 ;

	    }
	  }
	} 
}



void Compute_persts0_pl(double Chom11, double Chom12, 
                    double Chet11, double Chet12,
                    fftw_complex *dfdphi, fftw_complex *str_v0, 
                    fftw_complex *str_v1, fftw_complex *str_v2,
                    double *persts, int nx, int ny, 
		    int nz, double dx, double dy, double dz){

  int i, j, k, l;
  double e_temp, hphi, Ct11, Ct12;
  double str_v[3];


        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                 e_temp = dfdphi[l][Re];
                 hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);
 
                 Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
                 Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

                 str_v[0] = str_v0[l][Re];
                 str_v[1] = str_v1[l][Re];
                 str_v[2] = str_v2[l][Re];

                 persts[l]   = Ct11*str_v[0]*dx*dy*dz + 
                               Ct12*str_v[1]*dx*dy*dz +
                               Ct12*str_v[2]*dx*dy*dz ;
       
            }
	  }
	}  
}

void Compute_persts1_pl(double Chom11, double Chom12, 
                    double Chet11, double Chet12,
                    fftw_complex *dfdphi, fftw_complex *str_v0, 
                    fftw_complex *str_v1, fftw_complex *str_v2,
                    double *persts, int nx, int ny, 
		    int nz, double dx, double dy, double dz){

  int i, j, k, l;
  double e_temp, hphi, Ct11, Ct12;
  double str_v[3];


        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                 e_temp = dfdphi[l][Re];
                 hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);
 
                 Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
                 Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

                 str_v[0] = str_v0[l][Re];
                 str_v[1] = str_v1[l][Re];
                 str_v[2] = str_v2[l][Re];

                 persts[l]   = Ct12*str_v[0]*dx*dy*dz + 
                               Ct11*str_v[1]*dx*dy*dz +
                               Ct12*str_v[2]*dx*dy*dz ;
       
            }
	  }
	}  
}
void Compute_persts2_pl(double Chom11, double Chom12, 
                    double Chet11, double Chet12,
                    fftw_complex *dfdphi, fftw_complex *str_v0, 
                    fftw_complex *str_v1, fftw_complex *str_v2,
                    double *persts, int nx, int ny, 
		    int nz, double dx, double dy, double dz){

  int i, j, k, l;
  double e_temp, hphi, Ct11, Ct12;
  double str_v[3];


        for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                 e_temp = dfdphi[l][Re];
                 hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);
 
                 Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
                 Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

                 str_v[0] = str_v0[l][Re];
                 str_v[1] = str_v1[l][Re];
                 str_v[2] = str_v2[l][Re];

                 persts[l]   = Ct12*str_v[0]*dx*dy*dz + 
                               Ct12*str_v[1]*dx*dy*dz +
                               Ct11*str_v[2]*dx*dy*dz ;
       
            }
	  }
	}  
}

void Compute_persts3_pl(double Chom44, double Chet44, 
                    fftw_complex *dfdphi, fftw_complex *str_v3, 
                    double *persts, int nx, int ny, int nz,
		    double dx, double dy, double dz){
  int i, j, k, l;
  double e_temp, hphi, Ct44;      
  
  for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                 e_temp = dfdphi[l][Re];
                 hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);
 
                 Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

                persts[l] = Ct44*str_v3[l][Re]*dx*dy*dz; 
            }
	  }
	}  
}

void Compute_persts4_pl(double Chom44, double Chet44, 
                    fftw_complex *dfdphi, fftw_complex *str_v4, 
                    double *persts, int nx, int ny, int nz,
		    double dx, double dy, double dz){
  int i, j, k, l;
  double e_temp, hphi, Ct44;      
  
  for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                 e_temp = dfdphi[l][Re];
                 hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);
 
                 Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

                persts[l] = Ct44*str_v4[l][Re]*dx*dy*dz; 
            }
	  }
	}  
}

void Compute_persts5_pl(double Chom44, double Chet44, 
                    fftw_complex *dfdphi, fftw_complex *str_v5, 
                    double *persts, int nx, int ny, int nz,
		    double dx, double dy, double dz){
  int i, j, k, l;
  double e_temp, hphi, Ct44;      
  
  for (i = 0; i < nx; i++){
          for (j = 0; j < ny; j++){
            for (k = 0; k < nz; k++){
                l = k + nz * (j + i * ny);
                 e_temp = dfdphi[l][Re];
                 hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);
 
                 Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

                persts[l] = Ct44*str_v5[l][Re]*dx*dy*dz; 
            }
	  }
	}  
}


void Compute_homstr_pl(double *hom_strain_v, double S11, 
                    double S12, double S44, 
                    double *sigappl_v, double avgeigsts0,
                    double avgeigsts1, double avgeigsts2,
                    double avgeigsts3, double avgeigsts4,
		    double avgeigsts5,
                    double avgpersts0, double avgpersts1,
                    double avgpersts2, double avgpersts3,
                    double avgpersts4, double avgpersts5){
 hom_strain_v[0] = (S11)*(sigappl_v[0] + avgeigsts0- avgpersts0) + 
                   (S12)*(sigappl_v[1] + avgeigsts1 -avgpersts1) +
                   (S12)*(sigappl_v[2] + avgeigsts2 -avgpersts2);

 hom_strain_v[1] = (S12)*(sigappl_v[0] + avgeigsts0- avgpersts0) + 
                   (S11)*(sigappl_v[1] + avgeigsts1- avgpersts1) +
                   (S12)*(sigappl_v[2] + avgeigsts2- avgpersts2);

 hom_strain_v[2] = (S12)*(sigappl_v[0] + avgeigsts0- avgpersts0) + 
                   (S12)*(sigappl_v[1] + avgeigsts1- avgpersts1) +
                   (S11)*(sigappl_v[2] + avgeigsts2- avgpersts2);

 hom_strain_v[3] = (S44)*(sigappl_v[3] + avgeigsts3 - avgpersts3); 

 hom_strain_v[4] = (S44)*(sigappl_v[4] + avgeigsts4 - avgpersts4); 

 hom_strain_v[5] = (S44)*(sigappl_v[5] + avgeigsts5 - avgpersts5); 
}

void Compute_ts_pl(double Chom11, double Chom12, 
                double Chom44, double Chet11, 
                double Chet12, double Chet44, 
                fftw_complex *ts0, fftw_complex *ts1,
                fftw_complex *ts2, fftw_complex *ts3,
                fftw_complex *ts4, fftw_complex *ts5,
                fftw_complex *str_v0, fftw_complex *str_v1,
                fftw_complex *str_v2, fftw_complex *str_v3, 
                fftw_complex *str_v4, fftw_complex *str_v5, 
                fftw_complex *dfdphi, double epszero,
	        double *plastic0, double *plastic1, double *plastic2, 	
	        double *plastic3, double *plastic4, double *plastic5, 	
                double *hom_strain_v, int nx, int ny, int nz){

int i, j, k,l;
double e_temp, hphi, Ct11, Ct12, Ct44, Cin11, Cin12, Cin44, eig11, eig22, eig33, eig23, eig13, eig12;
double pl_temp1, pl_temp2, pl_temp3, pl_temp4, pl_temp5, pl_temp6;
double temp_v[6];

for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
    for (k = 0; k < nz; k++){
       l = k + nz *  (j + i *ny);
        e_temp = dfdphi[l][Re];
	pl_temp1 = plastic0[l];
	pl_temp2 = plastic1[l];
	pl_temp3 = plastic2[l];
	pl_temp4 = plastic3[l];
	pl_temp5 = plastic4[l];
	pl_temp6 = plastic5[l];

        hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

        Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
        Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);
        Ct44 = (Chom44) + (Chet44)*(2.0*hphi - 1.0);

        Cin11 = Ct11 - (Chom11);
        Cin12 = Ct12 - (Chom12);
        Cin44 = Ct44 - (Chom44);

        eig11 = (epszero)*hphi + pl_temp1;
        eig22 = (epszero)*hphi + pl_temp2;
        eig33 = (epszero)*hphi + pl_temp3;
        eig23 = (0.0)*hphi + pl_temp4;
        eig13 = (0.0)*hphi + pl_temp5;
        eig12 = (0.0)*hphi + pl_temp6;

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

  ts3[l][Re] = Ct44*(eig23 -1.0*(hom_strain_v[3]))-
                 Cin44*temp_v[3];

  ts4[l][Re] = Ct44*(eig13 -1.0*(hom_strain_v[4]))-
                 Cin44*temp_v[4];

  ts5[l][Re] = Ct44*(eig12 -1.0*(hom_strain_v[5]))-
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

void Update_disp_pl(int nx, int ny, int nz,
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

void Compute_sq_diff_disp_pl(fftw_complex  *unewx, 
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

void Copy_new_sol_pl(fftw_complex *unewx,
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

void Compute_dfeldphi_pl(fftw_complex *str_v0,
                      fftw_complex *str_v1, 
                      fftw_complex *str_v2,
                      fftw_complex *str_v3,
                      fftw_complex *str_v4,
                      fftw_complex *str_v5,
                      fftw_complex *dfdphi,
                      fftw_complex *dfeldphi,
                      double Chom11, double Chom12, 
                      double Chom44, double Chet11, 
                      double Chet12, double Chet44,
                      double *hom_strain_v, double epszero,
		      double *plastic0, double *plastic1, double* plastic2, 
		      double *plastic3, double *plastic4, double* plastic5, 
                      int nx, int ny, int nz){

   int i, j, k, l;
   double hphi_p, e_temp, str_v[6], estr[6], hstr[6];
   double hphi, Ct11, Ct12;


    for (i = 0; i < nx; i++){
       for (j = 0; j < ny; j++){
         for (k = 0; k < nz; k++){
             l = k + nz *  (j + i *ny);
 
	   e_temp = dfdphi[l][Re];
	   hphi   = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp-15.0*e_temp  + 10.0);
	   hphi_p = (30.0*e_temp*e_temp*(1.0-e_temp)*(1.0-e_temp));           

	   Ct11 = (Chom11) + (Chet11)*(2.0*hphi - 1.0);
	   Ct12 = (Chom12) + (Chet12)*(2.0*hphi - 1.0);

	   str_v[0] = str_v0[l][Re];
	   str_v[1] = str_v1[l][Re];
	   str_v[2] = str_v2[l][Re];
	   str_v[3] = str_v3[l][Re];
	   str_v[4] = str_v4[l][Re];
	   str_v[5] = str_v5[l][Re];

	   estr[0] = (epszero)*hphi + plastic0[l];
	   estr[1] = (epszero)*hphi + plastic1[l];
	   estr[2] = (epszero)*hphi + plastic2[l];
	   estr[3] = (0.0)*hphi + plastic3[l];
	   estr[4] = (0.0)*hphi + plastic4[l];
	   estr[5] = (0.0)*hphi + plastic5[l];
	 
	   hstr[0] = hom_strain_v[0];
	   hstr[1] = hom_strain_v[1];
	   hstr[2] = hom_strain_v[2];
	   hstr[3] = hom_strain_v[3];
	   hstr[4] = hom_strain_v[4];
	   hstr[5] = hom_strain_v[5];

	   dfeldphi[l][Re] = 0.5*
		       ((Chet11)*2.0*hphi_p*
			(hstr[0]+str_v[0]-estr[0])
		       *(hstr[0]+str_v[0]-estr[0])
		       +(Chet11)*2.0*hphi_p*
			(hstr[1]+str_v[1]-estr[1])
		       *(hstr[1]+str_v[1]-estr[1])
		       +(Chet11)*2.0*hphi_p*
			(hstr[2]+str_v[2]-estr[2])
		       *(hstr[2]+str_v[2]-estr[2])
		       +2.0*(Chet12)*2.0*hphi_p*
			(hstr[0]+str_v[0]-estr[0])
		       *(hstr[1]+str_v[1]-estr[1])
		       +2.0*(Chet12)*2.0*hphi_p*
			(hstr[0]+str_v[0]-estr[0])
		       *(hstr[2]+str_v[2]-estr[2])
		       +2.0*(Chet12)*2.0*hphi_p*
			(hstr[1]+str_v[1]-estr[1])
		       *(hstr[2]+str_v[2]-estr[2])
		       +4.0*(Chet44)*2.0*hphi_p*
			(hstr[3]+str_v[3]-estr[3])
		       *(hstr[3]+str_v[3]-estr[3])
		       +4.0*(Chet44)*2.0*hphi_p*
			(hstr[4]+str_v[4]-estr[4])
		       *(hstr[4]+str_v[4]-estr[4])
		       +4.0*(Chet44)*2.0*hphi_p*
			(hstr[5]+str_v[5]-estr[5])
		       *(hstr[5]+str_v[5]-estr[5])) -
		       (
			Ct11*
			(hstr[0]+str_v[0]-estr[0])*
			(epszero)*hphi_p +
			Ct11*
			(hstr[1]+str_v[1]-estr[1])*
			(epszero)*hphi_p +
			Ct11*
			(hstr[2]+str_v[2]-estr[2])*
			(epszero)*hphi_p +
			Ct12*
			(hstr[1]+str_v[1]-estr[1])*
			(epszero)*hphi_p +
			Ct12*
			(hstr[1]+str_v[1]-estr[1])*
			(epszero)*hphi_p +
			Ct12*
			(hstr[0]+str_v[0]-estr[0])*
			(epszero)*hphi_p +
			Ct12*
			(hstr[0]+str_v[0]-estr[0])*
			(epszero)*hphi_p +
			Ct12*
			(hstr[2]+str_v[2]-estr[2])*
			(epszero)*hphi_p + 
			Ct12*
			(hstr[2]+str_v[2]-estr[2])*
			(epszero)*hphi_p);

	     dfeldphi[l][Im] = 0.0;   
	 }
       }
    }
}  
void normalize1_pl(fftw_complex *x, double sizescale, int nx,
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



void InhomElast_pl(){
  int              i, j, k, l;
  int              converge=1,iter=1, FALSE = 0;
  int              complex_size, double_size;
  double           *Ctotal11, *Ctotal12, *Ctotal44;
  double           *eigsts0, *eigsts1, *eigsts2;
  double           *eigsts3, *eigsts4, *eigsts5;
  double           *persts0, *persts1, *persts2;
  double           *persts3, *persts4, *persts5;
  //double           *dummy;
  double            hom_strain_v[6];
  double           disperror;
  double           Cavg11, Cavg12, Cavg44;
  double           S11, S12, S44;
  double           avgeigsts0, avgeigsts1, avgeigsts2;
  double           avgeigsts3, avgeigsts4, avgeigsts5;
  double           avgpersts0, avgpersts1, avgpersts2;
  double           avgpersts3, avgpersts4, avgpersts5;
//  double           *sigma_v[6];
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
  eigsts3  = (double*)malloc(sizeof (double) * nx * ny * nz); 
  eigsts4  = (double*)malloc(sizeof (double) * nx * ny * nz); 
  eigsts5  = (double*)malloc(sizeof (double) * nx * ny * nz); 


  persts0  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts1  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts2  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts3  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts4  = (double*)malloc (sizeof (double) * nx * ny * nz); 
  persts5  = (double*)malloc (sizeof (double) * nx * ny * nz);

  
 /* sigma_v[0]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[1]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[2]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[3]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[4]  = (double*)malloc (sizeof (double) * nx * ny * nz);
  sigma_v[5]  = (double*)malloc (sizeof (double) * nx * ny * nz);
*/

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
      dfeldphi[l][Re]= 0.0;
      dfeldphi[l][Im]= 0.0;

      error[l] = 0.0;       


       }
     }       
   }

Compute_Ctotal_pl(dfdphi, nx, ny, nz, 
                  Ctotal11, Chom11, 
                  Chet11, dx, dy, dz);

Compute_Ctotal_pl(dfdphi, nx, ny, nz, 
                  Ctotal12, Chom12, 
                  Chet12, dx, dy, dz);

Compute_Ctotal_pl(dfdphi, nx, ny, nz, 
                  Ctotal44, Chom44, 
                  Chet44, dx, dy, dz);



/*fp1 = fopen ("Cmat.txt", "w");
for (i = 0; i < nx; i++){
    l = (nz/2) + nz * (ny/2 + i * ny);	
    fprintf(fp1, "%d\t%le\t%le\t%le\n", i, Ctotal11[l], Ctotal12[l], Ctotal44[l]);
}
fclose(fp1);
*/
   Cavg11 = 0.0;
   Cavg12 = 0.0;
   Cavg44 = 0.0;
   
   for(i = 0; i < nx; i++){
     for(j = 0; j < ny; j++){
       for(k = 0; k < nz; k++){
          l = k + nz*(j + i * ny);
	  Cavg11 = Cavg11 + Ctotal11[l];  
          Cavg12 = Cavg12 + Ctotal12[l];  
          Cavg44 = Cavg44 + Ctotal44[l];  
       }
     }  
   } 
  

   Cavg11 *= sizescale/(dx*dy*dz);
   Cavg12 *= sizescale/(dx*dy*dz);
   Cavg44 *= sizescale/(dx*dy*dz);
//printf("Cavg11pl=%le\t Cavg12pl=%le\t Cavg44pl = %le\n", Cavg11,Cavg12, Cavg44);
///////...imp: Calculate C_avg...//////
 S11 = 0.0;
 S12 = 0.0;
 S44 = 0.0;

  S11 = ((Cavg11) + (Cavg12))/((Cavg11)*(Cavg11) + (Cavg11)*(Cavg12)-
           2.0*(Cavg12)*(Cavg12));
  S12 = (-1.0*(Cavg12))/((Cavg11)*(Cavg11) + (Cavg11)*(Cavg12) -
          2.0*(Cavg12)*(Cavg12));
  S44 = 1.0/(Cavg44);


//Compute_Sij(Cavg11, Cavg12,Cavg44,
//             S11, S12, S44);


//printf("S11pl=%le\t S12pl=%le\t S44pl = %le\n", S11,S12, S44);



Compute_eigsts0_pl(Chom11, Chom12,
                    Chet11, Chet12,
                     dfdphi, eigsts0,
		     plastic0, plastic1,
		     plastic2,
                     epszero, nx, ny, nz, 
                     dx, dy, dz);

Compute_eigsts1_pl(Chom11, Chom12,
                    Chet11, Chet12,
                     dfdphi, eigsts1,
		     plastic0, plastic1,
		     plastic2,
                     epszero, nx, ny, nz, 
                     dx, dy, dz);

Compute_eigsts2_pl(Chom11, Chom12,
                    Chet11, Chet12,
                     dfdphi, eigsts2,
		     plastic0, plastic1,
		     plastic2,
                     epszero, nx, ny, nz, 
                     dx, dy, dz);

Compute_eigsts3_pl(Chom44,
                   Chet44,
                   dfdphi, eigsts3,
                   plastic3,
		   nx, ny, nz, 
                   dx, dy, dz);

Compute_eigsts4_pl(Chom44,
                   Chet44,
                   dfdphi, eigsts4,
                   plastic4,
		   nx, ny, nz, 
                   dx, dy, dz);

Compute_eigsts5_pl(Chom44,
                   Chet44,
                   dfdphi, eigsts5,
                   plastic5,
		   nx, ny, nz, 
                   dx, dy, dz);





avgeigsts0 = 0.0;
avgeigsts1 = 0.0;
avgeigsts2 = 0.0;
avgeigsts3 = 0.0;
avgeigsts4 = 0.0;
avgeigsts5 = 0.0;

///find ave_eigen stress
  for(i = 0; i < nx; i++){
     for(j = 0; j < ny; j++){
       for(k = 0; k < nz; k++){
          l = k + nz*(j + i * ny);
	  avgeigsts0 = avgeigsts0 + eigsts0[l];  
	  avgeigsts1 = avgeigsts1 + eigsts1[l];  
	  avgeigsts2 = avgeigsts2 + eigsts2[l];  
	  avgeigsts3 = avgeigsts3 + eigsts3[l];  
	  avgeigsts4 = avgeigsts4 + eigsts4[l];  
	  avgeigsts5 = avgeigsts5 + eigsts5[l];  
       }
     }  
   } 
  

   avgeigsts0 *= sizescale/(dx*dy*dz);
   avgeigsts1 *= sizescale/(dx*dy*dz);
   avgeigsts2 *= sizescale/(dx*dy*dz);
   avgeigsts3 *= sizescale/(dx*dy*dz);
   avgeigsts4 *= sizescale/(dx*dy*dz);
   avgeigsts5 *= sizescale/(dx*dy*dz);


//printf("avgeigsts0pl=%le\t avgeigsts1pl=%le\t avgeigsts2pl = %le\n", avgeigsts0,avgeigsts1, avgeigsts2);
//printf("avgeigsts3pl=%le\t avgeigsts4pl=%le\t avgeigsts5pl = %le\n", avgeigsts3,avgeigsts4, avgeigsts5);

     fftw_execute_dft(p_up, ux, ux);
     fftw_execute_dft(p_up, uy, uy);
     fftw_execute_dft(p_up, uz, uz);

     Compute_perstr_pl(nx, ny, nz,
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

     normalize1_pl(str_v0, sizescale,nx,ny, nz);
     normalize1_pl(str_v1, sizescale,nx,ny, nz);
     normalize1_pl(str_v2, sizescale,nx,ny, nz);
     normalize1_pl(str_v3, sizescale,nx,ny, nz);
     normalize1_pl(str_v4, sizescale,nx,ny, nz);
     normalize1_pl(str_v5, sizescale,nx,ny, nz);


     normalize1_pl(ux, sizescale,nx,ny, nz);
     normalize1_pl(uy, sizescale,nx,ny, nz);
     normalize1_pl(uz, sizescale,nx,ny, nz);

/*
fp1 = fopen ("inhomdisp.txt", "w");
for (i = 0; i < nx; i++){
for (k = 0; k < nz; k++){
    l = (k) + nz * (ny/2 + i * ny);	
   // fprintf(fp1, "%d\t%d\t%le\t%le\t%le\n", i, k, str_v0[l][Re], str_v1[l][Re], str_v2[l][Re]);
    fprintf(fp1, "%d\t%d\t%le\t%le\t%le\n", i, k, ux[l][Re], uy[l][Re], uz[l][Re]);
}
fprintf(fp1, "\n");
}
fclose(fp1);
*/



     while (converge != FALSE){

     Compute_persts0_pl(Chom11, Chom12, 
                    Chet11, Chet12,
                   dfdphi, str_v0, 
                   str_v1, str_v2,
                   persts0, nx, ny, 
		   nz, dx, dy,dz);

      Compute_persts1_pl(Chom11, Chom12, 
                     Chet11, Chet12,
                    dfdphi, str_v0, 
                    str_v1, str_v2,
                    persts1, nx, ny, 
		    nz, dx, dy,dz);


Compute_persts2_pl(Chom11, Chom12, 
                Chet11, Chet12,
                dfdphi,str_v0, 
                str_v1,str_v2,
                persts2, nx, ny, 
		nz, dx, dy, dz);

Compute_persts3_pl(Chom44,Chet44, 
                    dfdphi, str_v3, 
                    persts3, nx,ny, nz,
		    dx, dy,dz);

 Compute_persts4_pl(Chom44,Chet44, 
                  dfdphi, str_v4, 
                  persts4,nx, ny, nz,
		  dx, dy, dz);

 Compute_persts5_pl(Chom44, Chet44, 
                  dfdphi,str_v5, 
                  persts5, nx,  ny,  nz,
		  dx, dy, dz);  

/*
fp1 = fopen ("inhomdisp.txt", "w");
for (i = 0; i < nx; i++){
for (k = 0; k < nz; k++){
    l = (k) + nz * (ny/2 + i * ny);	
    fprintf(fp1, "%d\t%d\t%le\t%le\t%le\n", i, k, persts0[l], persts1[l], persts2[l]);
}
fprintf(fp1, "\n");
}
fclose(fp1);
*/



//Calculate...avg stress.......//
avgpersts0 = 0.0; 
avgpersts1 = 0.0;
avgpersts2 = 0.0;
avgpersts3 = 0.0;
avgpersts4 = 0.0;
avgpersts5 = 0.0;

  for(i = 0; i < nx; i++){
     for(j = 0; j < ny; j++){
       for(k = 0; k < nz; k++){
          l = k + nz*(j + i * ny);
	  avgpersts0 = avgpersts0 + persts0[l];  
	  avgpersts1 = avgpersts1 + persts1[l];  
	  avgpersts2 = avgpersts2 + persts2[l];  
	  avgpersts3 = avgpersts3 + persts3[l];  
	  avgpersts4 = avgpersts4 + persts4[l];  
	  avgpersts5 = avgpersts5 + persts5[l];  
       }
     }  
   } 
  

   avgpersts0 *= sizescale/(dx*dy*dz);
   avgpersts1 *= sizescale/(dx*dy*dz);
   avgpersts2 *= sizescale/(dx*dy*dz);
   avgpersts3 *= sizescale/(dx*dy*dz);
   avgpersts4 *= sizescale/(dx*dy*dz);
   avgpersts5 *= sizescale/(dx*dy*dz);



//printf("avgpersts0=%le\t avgpersts1=%le\t avgpersts2 = %le\n", avgpersts0,avgpersts1, avgpersts2);



Compute_homstr_pl  ( hom_strain_v, S11, 
                     S12, S44, 
                     sigappl_v, avgeigsts0,
                     avgeigsts1,avgeigsts2,
                     avgeigsts3,avgeigsts4,
		     avgeigsts5,
                     avgpersts0,avgpersts1,
                     avgpersts2,avgpersts3,
                     avgpersts4,avgpersts5);

//printf("hom_strain_v[3]=%le\t hom_strain_v[4]=%le\t hom_strain_v[4] = %le\n", hom_strain_v[3], hom_strain_v[4], hom_strain_v[5]);

/*  Compute_ts(Chom11,  Chom12, 
                Chom44, Chet11, 
                Chet12, Chet44, 
                str_v0, str_v1,
                str_v2, str_v3,
                str_v4, str_v5,
                str_v0, str_v1,
                str_v2, str_v3, 
                str_v4, str_v5, 
                dfdphi, epszero, 
                hom_strain_v, nx, ny, nz);
*/

  Compute_ts_pl(Chom11, Chom12, 
                Chom44, Chet11, 
                Chet12, Chet44, 
                 str_v0, str_v1,
                 str_v2, str_v3,
                 str_v4, str_v5,
                 str_v0, str_v1,
                 str_v2, str_v3,
                 str_v4, str_v5,
                dfdphi, epszero,
	        plastic0, plastic1, plastic2, 	
	        plastic3, plastic4, plastic5, 	
                hom_strain_v, nx, ny, nz);


     fftw_execute_dft(p_up, str_v0, str_v0);
     fftw_execute_dft(p_up, str_v1, str_v1);
     fftw_execute_dft(p_up, str_v2, str_v2);
     fftw_execute_dft(p_up, str_v3, str_v3);
     fftw_execute_dft(p_up, str_v4, str_v4);
     fftw_execute_dft(p_up, str_v5, str_v5);

  
     Update_disp_pl(nx, ny, nz,
                 dkx, dky, dkz,
                 Chom11, Chom12,
                 Chom44, str_v0,
                 str_v1, str_v2,
                 str_v3, str_v4,
                 str_v5, unewx,
                 unewy, unewz);

     Compute_perstr_pl(nx, ny, nz,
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


     normalize1_pl(unewx, sizescale,nx,ny, nz);
     normalize1_pl(unewy, sizescale,nx,ny, nz);
     normalize1_pl(unewz, sizescale,nx,ny, nz);

     normalize1_pl(str_v0, sizescale,nx,ny, nz);
     normalize1_pl(str_v1, sizescale,nx,ny, nz);
     normalize1_pl(str_v2, sizescale,nx,ny, nz);
     normalize1_pl(str_v3, sizescale,nx,ny, nz);
     normalize1_pl(str_v4, sizescale,nx,ny, nz);
     normalize1_pl(str_v5, sizescale,nx,ny, nz);

/*fp1 = fopen ("inhomdisp_pl.txt", "w");
for (i = 0; i < nx; i++){
for (k = 0; k < nz; k++){
    l = (k) + nz * (ny/2 + i * ny);	
    fprintf(fp1, "%d\t%d\t%le\t%le\t%le\n", i, k, unewx[l][Re], unewy[l][Re], unewz[l][Re]);
}
fprintf(fp1, "\n");
}
fclose(fp1);
  */  
     
     
     
     
     Compute_sq_diff_disp_pl(unewx, 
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
     Copy_new_sol_pl(unewx,
                  unewy, 
                  unewz, 
                  ux, 
                  uy,
                  uz,
                   nx, ny, nz);
    }


     Compute_persts0_pl(Chom11, Chom12, 
                    Chet11, Chet12,
                   dfdphi, str_v0, 
                   str_v1, str_v2,
                   persts0, nx, ny, 
		   nz, dx, dy,dz);

      Compute_persts1_pl(Chom11, Chom12, 
                     Chet11, Chet12,
                    dfdphi, str_v0, 
                    str_v1, str_v2,
                    persts1, nx, ny, 
		    nz, dx, dy,dz);


Compute_persts2_pl(Chom11, Chom12, 
                Chet11, Chet12,
                dfdphi,str_v0, 
                str_v1,str_v2,
                persts2, nx, ny, 
		nz, dx, dy, dz);

Compute_persts3_pl(Chom44,Chet44, 
                    dfdphi, str_v3, 
                    persts3, nx,ny, nz,
		    dx, dy,dz);

 Compute_persts4_pl(Chom44,Chet44, 
                  dfdphi, str_v4, 
                  persts4,nx, ny, nz,
		  dx, dy, dz);

 Compute_persts5_pl(Chom44, Chet44, 
                  dfdphi,str_v5, 
                  persts5, nx,  ny,  nz,
		  dx, dy, dz);  

  //Calculate...avg stress.......//

  for(i = 0; i < nx; i++){
     for(j = 0; j < ny; j++){
       for(k = 0; k < nz; k++){
          l = k + nz*(j + i * ny);
	  avgpersts0 = avgpersts0 + persts0[l];  
	  avgpersts1 = avgpersts1 + persts1[l];  
	  avgpersts2 = avgpersts2 + persts2[l];  
	  avgpersts3 = avgpersts3 + persts3[l];  
	  avgpersts4 = avgpersts4 + persts4[l];  
	  avgpersts5 = avgpersts5 + persts5[l];  
       }
     }  
   } 
  

   avgpersts0 *= sizescale/(dx*dy*dz);
   avgpersts1 *= sizescale/(dx*dy*dz);
   avgpersts2 *= sizescale/(dx*dy*dz);
   avgpersts3 *= sizescale/(dx*dy*dz);
   avgpersts4 *= sizescale/(dx*dy*dz);
   avgpersts5 *= sizescale/(dx*dy*dz);

  

Compute_homstr_pl  ( hom_strain_v, S11, 
                     S12, S44, 
                     sigappl_v, avgeigsts0,
                     avgeigsts1,avgeigsts2,
                     avgeigsts3,avgeigsts4,
		     avgeigsts5,
                     avgpersts0,avgpersts1,
                     avgpersts2,avgpersts3,
                     avgpersts4,avgpersts5);




  Compute_dfeldphi_pl(str_v0,
                      str_v1, 
                      str_v2,
                      str_v3,
                      str_v4,
                      str_v5,
                      dfdphi,
                      dfeldphi,
                      Chom11, Chom12, 
                      Chom44, Chet11, 
                      Chet12, Chet44,
                      hom_strain_v, epszero,
		      plastic0, plastic1,  plastic2, 
		      plastic3, plastic4,  plastic5, 
                      nx, ny, nz);









/*
  fp2 = fopen("Elast_energy_pl.txt","w");
   for (i = 0; i < nx; i++){
    for (j = 0; j < ny; j++){
       
      l = nz/2+nz*(j+i*ny);
      fprintf(fp2,"%d\t%d\t%le\n", i, j,dfeldphi[l][Re]); 

     }
    fprintf(fp2, "\n");
   } 
   fclose(fp2);

*/
  
  
   for (i = 0; i < nx; i++){
    for (j = 0; j < ny; j++){
     for (k = 0; k < nz; k++){
       
      l = k+nz*(j+i*ny);
            double    e_temp = dfdphi[l][Re];
            double    hphi = e_temp*e_temp*e_temp*(6.0*e_temp*e_temp - 15.0*e_temp  + 10.0);

            double    eig11 = (epszero)*hphi*dx*dy*dz;
            double    eig22 = (epszero)*hphi*dx*dy*dz;
            double    eig33 = (epszero)*hphi*dx*dy*dz;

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

   fp1 = fopen("Sigma_pl.txt","w");

//   for (i = 0; i < nx; i++){
    for (j = 0; j < ny; j++){
       
      l = nz/2+nz*(j+nx/2*ny);
    //  fprintf(fp1,"%d\t%d\t%lf\t%lf\t%lf\n", i, j, sigma_v[0][l], sigma_v[1][l], sigma_v[2][l]); 
      fprintf(fp1,"%d\t%lf\t%lf\t%lf\n", j, sigma_v[0][l], sigma_v[1][l], sigma_v[2][l]); 

    // }
   // fprintf(fp1, "\n");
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
  free(eigsts3);
  free(eigsts4);
  free(eigsts5);



  free(persts0);
  free(persts1);
  free(persts2);
  free(persts3);
  free(persts4);
  free(persts5);

  free(Ctotal11);
  free(Ctotal12);
  free(Ctotal44);

/*  free(sigma_v[0]);
  free(sigma_v[1]);
  free(sigma_v[2]);
  free(sigma_v[3]);
  free(sigma_v[4]);
  free(sigma_v[5]);
  */ 
  free(error);

}
