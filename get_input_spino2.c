#include"binary.h"
void
Get_Input_Spino (char *fnin, char *fnout)
{
 FILE *fpin, *fpcout;
 char  param[100],fn[100];

 if (!(fpcout = fopen (fnout, "w"))) {
  printf ("File:%s could not be opened \n", fnout);
  exit (1);
 }
 fprintf (fpcout, "The name of this file is : %s \n", fnout);
 fprintf (fpcout, "Input is from            : %s \n", fnin);

 if (!(fpin = fopen (fnin, "r"))) {
  printf ("File: %s could not be opened \n", fnin);
  exit (1);
 }

 if(fscanf (fpin, "%s%d", param,&nx));
 if(fscanf (fpin, "%s%d", param,&ny));
 if(fscanf (fpin, "%s%d", param,&nz));
 if(fscanf (fpin, "%s%lf",param,&dx));
 if(fscanf (fpin, "%s%lf",param,&dy));
 if(fscanf (fpin, "%s%lf",param,&dz));
 if(fscanf (fpin, "%s%lf",param,&del_t1p));
 if(fscanf (fpin, "%s%ld",param,&SEED));
 if(fscanf (fpin, "%s%le",param,&Ln));
 if(fscanf (fpin, "%s%le",param,&interface_energy));
 if(fscanf (fpin, "%s%le",param,&diffusivity));
 if(fscanf (fpin, "%s%le",param,&relax_coeff));
 if(fscanf (fpin, "%s%le",param,&dt));
 if(fscanf (fpin, "%s%d", param,&num_steps));
 if(fscanf (fpin, "%s%le%s%le%s%le%s%lf", param, &f0A, param, &f0B, param, 
             &Vm, param, &alpha));
 if(fscanf (fpin, "%s%le%s%le" , param , &c_alpha_eq , param , &c_beta_eq));
 if(fscanf (fpin, "%s%le",param,&c0));
 if(fscanf (fpin, "%s%lf%s%lf",param,&ppt_size, param, &vf));
 if(fscanf (fpin, "%s%le%s%le%s%le", param, &C11m, param, &C12m, param,
             &C44m));
 if(fscanf (fpin, "%s%le%s%le%s%le", param, &C11p, param, &C12p, param,
             &C44p));
 if(fscanf (fpin, "%s%le", param, &epszero ));
 if(fscanf (fpin, "%s%le%le%le%le%le%le",param,&sigappl_v[0],&sigappl_v[1],
            &sigappl_v[2],&sigappl_v[3],&sigappl_v[4],&sigappl_v[5]));
 if(fscanf (fpin, "%s%le%le%le%le%le%le",param,&hom_strain_v[0],&hom_strain_v[1],
            &hom_strain_v[2],&hom_strain_v[3],&hom_strain_v[4],&hom_strain_v[5]));
 if(fscanf (fpin, "%s%d", param,&create_nuclei));
 if(fscanf (fpin, "%s%d", param,&t_prof1));
 if(fscanf (fpin, "%s%d", param,&t_prof2));
 if(fscanf (fpin, "%s%d", param,&numsteps_prof1));
 if(fscanf (fpin, "%s%d", param,&numsteps_prof2));
 if(fscanf (fpin, "%s%d", param,&time_elast));
 if(fscanf (fpin, "%s%d", param,&elast_int));
 if(fscanf (fpin, "%s%d", param,&initflag));
 if(fscanf (fpin, "%s%d", param,&initcount));
 if(fscanf (fpin, "%s%d", param,&fftw_flag));
 if(fscanf (fpin, "%s%d", param,&numGrains));
 fclose (fpin);

printf ("==================================================================\n");
 printf ("*                       KKS 3D ELASTCITY                         *\n");
 printf ("*    Developed at CMS Lab, KOOKMIN University*\n");
 printf ("==================================================================\n");

 printf ("nx=%d\n",nx);
 printf ("ny=%d\n",ny);
 printf ("nz=%d\n",nz);
 printf ("dx=%lf\n",dx);
 printf ("dy=%lf\n",dy);
 printf ("dz=%lf\n",dz);
 printf ("del_t1p=%lf\n",del_t1p);
 printf ("SEED=%ld\n",SEED);
 printf ("Interface width=%le\n",Ln);
 printf ("Interface_energy=%le\n", interface_energy);
 printf("diffusivity=%le\n",diffusivity);
 printf("relax_coeff=%le\n",relax_coeff);
 printf ("dt=%le\n",dt); 
 printf ("Simulation steps = %d\n", num_steps);
 printf ("Bulk free energy coefficients f0A=%le\t f0B=%le\nVm=%le\t alpha=%le\n",f0A,f0B, Vm,alpha);
 printf ( "c_alpha_eq=%le\tc_beta_eq=%le\n" , c_alpha_eq ,  c_beta_eq);
 printf ("SUPERSATURATION, c0 = %lf\n", c0);
 printf("ppt_size = %lf\t volume fraction = %lf\n", ppt_size, vf);
 printf ("======ELASTICITY PARAMETERS=======\n");
 printf ("C11m = %le, C12m = %le, C44m = %le\n", C11m, C12m, C44m);
 printf ("C11p = %le, C12p = %le, C44p = %le\n", C11p, C12p, C44p);
 printf ("epszero = %le\n", epszero);
 printf ("Applied stress \n");
 printf ("%.3le %.3le %.3le %.3le %.3le %.3le\n", 
     sigappl_v[0], sigappl_v[1], sigappl_v[2],
     sigappl_v[3], sigappl_v[4], sigappl_v[5]);
     printf ("homogenous strain \n");
 printf ("%.3le %.3le %.3le %.3le %.3le %.3le\n", 
     hom_strain_v[0], hom_strain_v[1], hom_strain_v[2],
     hom_strain_v[3], hom_strain_v[4], hom_strain_v[5]);
 printf ("=====MICROSTRUCTURE INFORMATION=====\n");
 printf ("Initflag = %d\n", initflag);

 if(initflag == 1) {

    initcount = 0;
    if (create_nuclei == 0)
      printf ("Single precipitate simulation\n");
    else if (create_nuclei == 1)
      printf ("Random nuclei generated with given volume fraction\n");
    else if (create_nuclei == 2)
      printf ("Random nuclei generated based on CNT\n");

 } 
 else if (initflag == 2)
      printf ("Quad precipitate simulation\n");

 else
 {

    sprintf (fn,"conf.%06d", initcount);     
    printf ("Configuration read from file %s\n",fn);

 }
 
 printf ("fftw_flag = %d\n", fftw_flag);
 printf ("number of grains = %d\n", numGrains);
 
 fprintf (fpcout, "nx %d\n", nx);
 fprintf (fpcout, "ny %d\n", ny);
 fprintf (fpcout, "ny %d\n", nz);
 fprintf (fpcout, "dx %lf\n",dx);
 fprintf (fpcout, "dy %lf\n",dy);
 fprintf (fpcout, "dz %lf\n",dz);
 fprintf (fpcout, "dt %lf\n",del_t1p);
 fprintf (fpcout, "SEED=%ld\n",SEED);
  fprintf (fpcout, "Interface width=%le\n",Ln);
 fprintf (fpcout, "Interface_energy=%le\n", interface_energy);
 fprintf(fpcout, "diffusivity=%le\n",diffusivity);
 fprintf(fpcout, "relax_coeff=%le\n",relax_coeff);
 fprintf (fpcout, "dt=%le\n",dt); 
 fprintf (fpcout, "num_steps %d\n", num_steps);
 fprintf (fpcout, "f0A   %3.2f  f0B %3.2f Vm   %3.2f   alpha   %3.2f\n", 
          f0A , f0B, Vm , alpha);
 fprintf (fpcout, "c0 %lf\n", c0);
 fprintf (fpcout, "Ppt_size=%lf\tvf=%lf\n", ppt_size, vf);
fprintf (fpcout,"C11m = %le, C12m = %le, C44m = %le\n", C11m, C12m, C44m);
 fprintf (fpcout,"C11p = %le, C12p = %le, C44p = %le\n",C11p, C12p, C44p);
 fprintf (fpcout,"epszero = %le\n", epszero);
 fprintf (fpcout,"Applied stress \n");
 fprintf (fpcout,"%le %le %le %le %le %le\n", sigappl_v[0], sigappl_v[1], 
                       sigappl_v[2], sigappl_v[3], sigappl_v[4], sigappl_v[5]);
 fprintf (fpcout,"homogenous strain  \n");
 fprintf (fpcout,"%le %le %le %le %le %le\n", hom_strain_v[0], hom_strain_v[1], 
                       hom_strain_v[2], hom_strain_v[3], hom_strain_v[4], hom_strain_v[5]);
 
 fprintf (fpcout, "initflag %d\n", initflag);
 fprintf (fpcout, "interpolation %d\n", interpolation);
 fprintf (fpcout, "initcount %d\n", initcount);
 fprintf (fpcout, "fftw_flag %d\n", fftw_flag);
 fprintf (fpcout, "num of grains %d\n", numGrains);
 fclose  (fpcout);

}
