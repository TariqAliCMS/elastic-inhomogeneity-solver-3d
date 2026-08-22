#include "binary.h"
void Output_Conf (int steps){
 FILE    *fpt, *fpt2, *fpt3, *fpt4, *fpt5, *fpt6, *fpt7;
 char    fn[100],fn1[100], fn2[100], fn3[100], fn4[100], fn5[100], fn6[100];
 double  min, max;
int i,j,k,l; 
/* sprintf (fn, "conf.%07d", steps);

 fpt = fopen (fn, "w");
 fwrite (&comp[0][0], sizeof(double), nx*ny*nz, fpt);
 fwrite (&dfdphi[0][0], sizeof(double), nx*ny*nz, fpt);
 fclose (fpt);
*/
 min = 1.0;
 for (int i = 0; i < nx; i++) {
   for (int j = 0; j < ny; j++) {
     for (int k = 0; k < nz; k++) {
       if(comp[k+nz*(j+i*ny)][Re] < min) 
         min = comp[k+nz*(j+i*ny)][Re];
     }
   }
 }
 printf("Minimum in composition =%lf\n", min);
 max = 0.0;
 for (int i = 0; i < nx; i++) {
   for (int j = 0; j < ny; j++) {
     for (int k = 0; k < nz; k++) {
       if(comp[k+nz*(j+i*ny)][Re] > max) 
         max = comp[k+nz*(j+i*ny)][Re];
     }
   }
 }
 printf("Maximum in composition =%lf\n", max);
/*
 for (int i = 0; i < nx; i++){
   for (int j = 0; j < ny; j++){  
     for (int k = 0; k < nz; k++) {
       if (Re(dfdphi[k+nz*(j + i*ny)]) >= 0.5)
       {
        gridcount++;   
       }
     }  
   }      
 }
 
 rad =  pow((3.0*gridcount)/(4.0*3.142857143),1.0/3.0);
 k_bar = 1.0/rad;
*/ 
 //Finding c_alpha and c_beta at phi=0.5
/* 
 for (int i=nx/2;i<nx;i++){
     
     if (Re(dfdphi[ny/2 + i*ny]) <=0.5){
        x0 = i; 
     }
     if (Re(dfdphi[ny/2 + i*ny]) > 0.5){
         x1 = i;
         break;
     }
 }

 for (int i = nx/2; i < nx; i++){
     
     if ((Re(dfdphi[nz/2+nz*(ny/2+i*ny)]) < 0.05)){
        delta_cm = comp[nz/2+nz*(ny/2+i*ny)].x ;
        break;
     }   
 }

 delta_cp = comp[nz*(ny/2+(nx/2)*ny)].x - 1.0; 

 x2 = x0 + 
   ((x1-x0)/(Re(dfdphi[ny/2+(int)x1*ny]) - Re(dfdphi[ny/2+(int)x0*ny])))*
   (0.5-Re(dfdphi[ny/2+(int)x0*ny]));

 c_x2 = Re(comp[ny/2 + (int)x0*ny]) + 
       ((Re(comp[ny/2+(int)x1*ny]) - Re(comp[ny/2+(int)x0*ny]))/(x1-x0))*
       (x2 - x0);

 if (steps >= time_elast){  
 fpt2 = fopen("deltaC_vs_R.txt","a+");
 fprintf(fpt2,"%lf\t%lf\t%lf\t%lf\t%lf\t%lf\n",rad, k_bar, delta_cm, delta_cp, 
              min, max-1.0);
 fclose(fpt2);
 }*/
/*
for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
    for (k = 0; k < nz; k++){
        l = k + nz * (j + i * ny);
        sig_eff[l] = sqrt(0.5*((sigma_v[0][l] - sigma_v[1][l])*(sigma_v[0][l] - sigma_v[1][l])
			      + (sigma_v[1][l] - sigma_v[2][l])*(sigma_v[1][l] - sigma_v[2][l])
		              + (sigma_v[2][l] - sigma_v[0][l])*(sigma_v[2][l] - sigma_v[0][l])	      
	                      + 3.0*((sigma_v[3][l]* sigma_v[3][l]) + (sigma_v[4][l]* sigma_v[4][l])+(sigma_v[5][l]* sigma_v[5][l]))));
    
    }
  }

}

for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
    for (k = 0; k < nz; k++){
        l = k + nz * (j + i * ny);
        pl_eff[l] = (sqrt(2.0)/3.0)*sqrt(((plastic0[l] - plastic1[l])*(plastic0[l] - plastic1[l]))
                  + ((plastic1[l] - plastic2[l])*(plastic1[l] - plastic2[l]))
                  + ((plastic2[l] - plastic0[l])*(plastic2[l] - plastic0[l])));		  
    
    }
  }

}
avg_eff_pl = 0.0;
for (i = 0; i < nx; i++){
  for (j = 0; j < ny; j++){
    for (k = 0; k < nz; k++){
        l = k + nz * (j + i * ny);
        avg_eff_pl += pl_eff[l]; 
     }
  }
}  
avg_eff_pl *=sizescale;

 sprintf (fn, "/media/soumya/backup_1/KMU_FORUM/kks_check/1par/prof_gp.%07d", steps);
 sprintf (fn1,"/media/soumya/backup_1/KMU_FORUM/kks_check/1par/2Dprof.%07d",steps);
 sprintf (fn2,"/media/soumya/backup_1/KMU_FORUM/kks_check/1par/1Dprof.%07d",steps);

 fpt = fopen (fn, "w");
 fpt2 = fopen (fn1, "w");
 fpt3 = fopen (fn2, "w");

 for (int i = 0; i < nx; i++) {
  for (int j = 0; j < ny; j++) {
    for (int k = 0; k < nz; k++) {

      int l = k+nz*(j+i*ny);
      fprintf(fpt,"%d\t%d\t%d\t%lf\t%lf\n",i,j,k,comp[l][Re],dfdphi[l][Re]);
    }
  }
 }
 fclose(fpt); 
 for (int i = 0; i < nx; i++) {
   for (int j = 0; j < ny; j++) {
     int l = (nz/2)+nz*(j+i*ny);
     fprintf(fpt2,"%d\t%d\t%lf\t%lf\n",i,j,comp[l][Re],dfdphi[l][Re]);
   }
   fprintf(fpt2,"\n");
 }
 fclose(fpt2); 

 for (int i = 0; i < nx; i++) {
     int l = (nz/2)+nz*(ny/2+i*ny);
     fprintf(fpt3,"%d\t%lf\t%lf\n",i,comp[l][Re],dfdphi[l][Re]);
   }
 fclose(fpt3); 
if (elast_int == 1 && count >= time_elast ){

 sprintf (fn3,"/media/soumya/backup_1/KMU_FORUM/kks_check/1par/eff.%07d",steps);
 sprintf (fn4,"/media/soumya/backup_1/KMU_FORUM/kks_check/1par/eff_2D.%07d",steps);

 fpt4 = fopen (fn3, "w");
 fpt5 = fopen (fn4, "w");


 for (int i = 0; i < nx; i++) {
  for (int j = 0; j < ny; j++) {
    for (int k = 0; k < nz; k++) {

      int l = k+nz*(j+i*ny);
      fprintf(fpt4,"%d\t%d\t%d\t%lf\t%lf\n",i,j,k,sig_eff[l],pl_eff[l]);
    }
  }
 }
 fclose(fpt4); 

  for (int i = 0; i < nx; i++) {
   for (int j = 0; j < ny; j++) {
     int l = (nz/2)+nz*(j+i*ny);
     fprintf(fpt5,"%d\t%d\t%lf\t%lf\n",i,j,sig_eff[l],pl_eff[l]);
   }
   fprintf(fpt5,"\n");
 }
 fclose(fpt5); 
 }

 
 fpt5 = fopen ("/media/soumya/backup_1/KMU_FORUM/kks_check/1par/avg_pl.txt", "a");
 fprintf(fpt5, "%d\t%lf\n", count+initcount,  avg_eff_pl);
 fclose(fpt5);  */
 }

