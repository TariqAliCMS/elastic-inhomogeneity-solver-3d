#include "binary.h"
#define size 3
typedef struct Euler{
        double phi1;
        double phi;
        double phi2;
}Euler;

Euler euler[size];

void EulerAngle(char *file);

void calc_schmidtTensor(){
char *file = "Euler.dat";
    int system;
    EulerAngle(file);
     
    printf("Phi1 is %lf\n", euler->phi1);
    printf("Phi is %lf\n", euler->phi);
    printf("Phi2 is %lf\n", euler->phi2);
   
    int i,j,k,l; 
//..........Calculating the angles.......//  
    cphi1 = cos(euler->phi1);
    cphi = cos(euler->phi);
    cphi2 = cos(euler->phi2);
    sphi1 = sin(euler->phi1);
    sphi = sin(euler->phi);
    sphi2 = sin(euler->phi2);



//............Calculating the transformation matrix..............//

    p11 = cphi2*cphi1-sphi2*sphi1*cphi;
    p12 = -sphi2*cphi1-cphi2*sphi1*cphi;
    p13 = sphi1*sphi;
    p21 = cphi2*sphi1+sphi2*cphi1*cphi;
    p22 = -sphi2*sphi1+cphi2*cphi1*cphi;
    p23 = -cphi1*sphi;
    p31 = sphi2*sphi;
    p32 = cphi2*sphi;
    p33 = cphi;
  


   // printf("Enter the type of system\n");
  //  printf("system=");
  //  scanf("%d", &system);

  //  if (system != 0){
       printf("Presently Only one system is available,\n");	    
  //  }

  //  else{
  	 printf("Considering FCC system\n");    
         double  LatticeStruct[12][6] = 
	         { // { m0,  m1,  m2,  n0,  n1, n2}
		   { 0.0, -1.0, 1.0, -1.0, 1.0, 1.0},
		   {1.0, 0.0, 1.0, -1.0, 1.0, 1.0},
		   {1.0, 1.0, 0.0, -1.0, 1.0, 1.0},
		   { 0.0, -1.0, 1.0, 1.0, 1.0, 1.0},
		   {-1.0, 0.0, 1.0, 1.0, 1.0, 1.0},
		   {-1.0, 1.0, 0.0, 1.0, 1.0, 1.0},
		   {0.0, 1.0, 1.0, -1.0, -1.0, 1.0},
		   {1.0, 0.0, 1.0, -1.0, -1.0, 1.0},
		   {-1.0, 1.0, 0.0, -1.0, -1.0, 1.0},
		   {0.0, 1.0, 1.0, 1.0, -1.0, 1.0},
		   {-1.0, 0.0, 1.0, 1.0, -1.0, 1.0},
		   {1.0, 1.0, 0.0, 1.0, -1.0, 1.0},
	       };

/*          printf("FCC slip direction and planes\n"); //............printing the direction and planes (slip systems) of FCC..............//
        for (i = 0; i < 12; i++){
          for (j = 0; j < 6; j++){
              printf(" %lf\t ", LatticeStruct[i][j]);
          }
	  printf("\n");
        }
   
        printf("\n");
*/
    //.............Separating the slip directions <110>..............//    
        for (i = 0; i < 12; i++){
          for (j = 0; j < 3; j++){
	      mgl[i][j] = LatticeStruct[i][j]; 
	  }
        }


  
    //...........Calculating the norm of the slip directions....//
        for (i = 0; i < 12; i++){
            norm_m = sqrt(mgl[i][0] * mgl[i][0]
                   +  mgl[i][1] * mgl[i][1]
     	           +  mgl[i][2] * mgl[i][2]);

	
	    mgl[i][0] = mgl[i][0]/norm_m;
            mgl[i][1] = mgl[i][1]/norm_m;
            mgl[i][2] = mgl[i][2]/norm_m;
        }


 //.......Separating the slip planes {111}.......................//


        for (i = 0; i < 12; i++){
	      ngl[i][0] = LatticeStruct[i][3]; 
	      ngl[i][1] = LatticeStruct[i][4]; 
	      ngl[i][2] = LatticeStruct[i][5]; 
        }

     
    //...........Calculating the norm of the slip planes....//
        for (i = 0; i < 12; i++){
            norm_n = sqrt(ngl[i][0] * ngl[i][0]
                   +  ngl[i][1] * ngl[i][1]
     	           + ngl[i][2] * ngl[i][2]);

 	    ngl[i][0] = ngl[i][0]/norm_n;
            ngl[i][1] = ngl[i][1]/norm_n;
            ngl[i][2] = ngl[i][2]/norm_n;

         }
      


        printf("Calculating the Schmid tensor\n");
        
	for(i=0;i<12;i++){

           /*.....rotation of the normal to the sliding plan.....*/
         
	   rngl[0] = p11*ngl[i][0]+p12*ngl[i][1]+p13*ngl[i][2];
           rngl[1] = p21*ngl[i][0]+p22*ngl[i][1]+p23*ngl[i][2];
           rngl[2] = p31*ngl[i][0]+p32*ngl[i][1]+p33*ngl[i][2];

          /*....rotation of the sliding direction.......*/
           
	   rmgl[0] = p11*mgl[i][0]+p12*mgl[i][1]+p13*mgl[i][2];
           rmgl[1] = p21*mgl[i][0]+p22*mgl[i][1]+p23*mgl[i][2];
           rmgl[2] = p31*mgl[i][0]+p32*mgl[i][1]+p33*mgl[i][2];

    

         /*........ Calculation of the Schmid's tensor mu = m*n........ */
         
	   sgl[i][0] = rngl[0]*rmgl[0];
           sgl[i][1] = rngl[1]*rmgl[1];
           sgl[i][2] = rngl[2]*rmgl[2];
           sgl[i][3] = 1./2.*(rngl[1]*rmgl[2]+rngl[2]*rmgl[1]);
           sgl[i][4] = 1./2.*(rngl[0]*rmgl[2]+rngl[2]*rmgl[0]);
           sgl[i][5] = 1./2.*(rngl[0]*rmgl[1]+rngl[1]*rmgl[0]);

        }
/*      for (i = 0; i < 12; i++){
          for (j = 0; j < 6; j++){
              printf(" %lf\t ", sgl[i][j]);
          }
	  printf("\n");
        }

   // }*/



}

void EulerAngle(char *file) {

     //.......This function/subroutine reads the 'Euler.txt' file........//

     FILE *fp = NULL;
     int i = 0;

     if ((fp = fopen(file, "r")) == NULL){
	printf ("Error: Unable to open for reading\n");
        exit(EXIT_FAILURE);
     }
     while (fscanf(fp, "%lf%lf%lf", &euler[i].phi1, &euler[i].phi, &euler[i].phi2) !=EOF){
           i++;
     }
     fclose(fp);
 }

