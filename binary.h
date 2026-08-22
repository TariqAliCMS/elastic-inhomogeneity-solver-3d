#include<stdio.h>
#include<stddef.h>
#include<stdlib.h>
#include<math.h>
#include<omp.h>
#include<fftw3.h>
#include"nrutil.h"
#define PI acos(-1.0)
#define Tolerance 1.0e-15
#define COMPERR 1.0e-6
#define kB 1.38e-23
#define Re 0
#define Im 1 


unsigned fftw_flag;

long SEED;


fftw_complex *comp;
fftw_complex *dfdc;
/********************/
//fftw_complex *phi;
//fftw_complex *dfdphi;

double *phi;

/********************/

fftw_complex *varmobx, *varmoby, *varmobz;

fftw_complex *gradphix, *gradphiy, *gradphiz;
/*******************/
fftw_complex *dfeldphi;

fftw_plan p_up, p_dn;

  double C11m, C12m, C44m;
  double C11p, C12p, C44p;
int num_steps, numGrains;

int count, initcount, initflag, iteration, interpolation, calc_uzero;

double alloycomp, noise_level;

double dx, dy, dz, dt, delta;

int elast_int, t_prof1, t_prof2, numsteps_prof1, numsteps_prof2,
    time_elast;
int *elast_int_d;

double     sim_time, total_time;

int        nx, ny, nz, nx_half, ny_half, nz_half;
double     del_t1p;
int  *occupancy;
//Bulk free energy coefficients
double     f0A, f0B, Vm, sigma, width, alpha, w, vf;
double     *f0A_d, *f0B_d, *Vm_d, *w_d;

//Gradient energy coefficients associated with composition and structural
//order parameter fields
double     kappa_phi, *kappa_phi_d;
//Mobility of solute required for CH equation (mobility)
//Relaxation coefficient for CA equation (relax_coeff)
double     diffusivity, relax_coeff, interface_energy, interface_width;
double     *diffusivity_d, *relax_coeff_d;
//Excess solute concentration in matrix phase
double     c0, alloy_comp, *c0_d;
//flag for inhomogeneity: If inhom=1, system is elastically inhomogeneous
int        inhom;
double     ppt_size, *ppt_size_d;
double     c_alpha_eq, *c_alpha_eq_d, c_beta_eq, *c_beta_eq_d ;
double     wn, T, Ln, En, Tn;

FILE       *fpout;
double     dkx, dky, dkz;
double     epszero;
double     sizescale;
double     sigappl_v[6];
double     disperror;
double     mu_m, nu_m, Az_m;
double     mu_p, nu_p, Az_p;

double     Cp[6][6], Cm[6][6];
double     Cpinv[6][6], Cminv[6][6];

double     Chom11, Chom12, Chom13, Chom14, Chom15, Chom16, Chom21, Chom22, Chom23, Chom24, Chom25; 
double     Chom26, Chom31, Chom32, Chom33, Chom34, Chom35, Chom36, Chom41, Chom42, Chom43, Chom44, Chom45; 
double     Chom46, Chom51, Chom52, Chom53,Chom54, Chom55, Chom56, Chom61, Chom62, Chom63, Chom64, Chom65, Chom66;
double     Chet11, Chet12, Chet13, Chet14, Chet15, Chet16, Chet21, Chet22, Chet23, Chet24, Chet25; 
double     Chet26, Chet31, Chet32, Chet33, Chet34, Chet35, Chet36, Chet41, Chet42, Chet43, Chet44, Chet45; 
double     Chet46, Chet51, Chet52, Chet53,Chet54, Chet55, Chet56, Chet61, Chet62, Chet63, Chet64, Chet65, Chet66;
double     C11m, C12m, C13m, C14m, C15m, Cm16,C16m, C21m, C22m, C23m, C24m, C25m, C26m, C31m, C32m, C33m, C34m, C35m, C36m; 
double     C41m, C42m, C43m, C44m, C45m, C46m, C51m, C52m, C53m, C54m, C55m, C56m, C61m, C62m, C63m, C64m, C65m, C66m;
double     C11p, C12p, C13p, C14p, C15p, Cp16,C16p, C21p, C22p, C23p, C24p, C25p, C26p, C31p, C32p, C33p, C34p, C35p, C36p; 
double     C41p, C42p, C43p, C44p, C45p, C46p, C51p, C52p, C53p, C54p, C55p, C56p, C61p, C62p, C63p, C64p, C65p, C66p;

double     Chominv11, Chominv12, Chominv13, Chominv14, Chominv15, Chominv16, Chominv21, Chominv22, Chominv23, Chominv24, Chominv25; 
double     Chominv26, Chominv31, Chominv32, Chominv33, Chominv34, Chominv35, Chominv36, Chominv41, Chominv42, Chominv43, Chominv44, Chominv45; 
double     Chominv46, Chominv51, Chominv52, Chominv53,Chominv54, Chominv55, Chominv56, Chominv61, Chominv62, Chominv63, Chominv64, Chominv65, Chominv66;
double     Chetinv11, Chetinv12, Chetinv13, Chetinv14, Chetinv15, Chetinv16, Chetinv21, Chetinv22, Chetinv23, Chetinv24, Chetinv25; 
double     Chetinv26, Chetinv31, Chetinv32, Chetinv33, Chetinv34, Chetinv35, Chetinv36, Chetinv41, Chetinv42, Chetinv43, Chetinv44, Chetinv45; 
double     Chetinv46, Chetinv51, Chetinv52, Chetinv53,Chetinv54, Chetinv55, Chetinv56, Chetinv61, Chetinv62, Chetinv63, Chetinv64, Chetinv65, Chetinv66;
double     C11m, C12m, C13m, C14m, C15m, Cm16,C16m, C21m, C22m, C23m, C24m, C25m, C26m, C31m, C32m, C33m, C34m, C35m, C36m; 
double     C41m, C42m, C43m, C44m, C45m, C46m, C51m, C52m, C53m, C54m, C55m, C56m, C61m, C62m, C63m, C64m, C65m, C66m;
double     C11p, C12p, C13p, C14p, C15p, Cp16,C16p, C21p, C22p, C23p, C24p, C25p, C26p, C31p, C32p, C33p, C34p, C35p, C36p; 
double     C41p, C42p, C43p, C44p, C45p, C46p, C51p, C52p, C53p, C54p, C55p, C56p, C61p, C62p, C63p, C64p, C65p, C66p;

double     S11, S12, S44;
double     *dummy;
double     *plastic0, *plastic1, *plastic2, *plastic3, *plastic4, *plastic5;

double	 Chom[6][6];
double	 Chet[6][6];
double	 Chominv[6][6];
double	 Chetinv[6][6];
double     hom_strain_v[6];

double	 rotatedMatrix_p[6][6];
double	 Cp[6][6];

double rotatedMatrix_m[6][6];
double	 Cm[6][6];
    	
double           *sigma_v[6];
fftw_complex  *ux,*uy,*uz;
fftw_complex  *unewx,*unewy,*unewz;
fftw_complex  *str_v0, *str_v1, *str_v2, 
                   *str_v3, *str_v4, *str_v5;
fftw_complex *eigsts00, *eigsts10, *eigsts20;
fftw_complex *eigsts30, *eigsts40, *eigsts50;
fftw_complex *ts0, *ts1, *ts2, *ts3, *ts4, *ts5;




int calc_interface_energy, create_nuclei;

FILE *fpout;
double cphi1,sphi1,cphi,sphi,cphi2,sphi2;
    double p11, p12, p13, p21, p22, p23, p31, p32, p33;


    double cphi1m,sphi1m,cphim,sphim,cphi2m,sphi2m;
    double p11m, p12m, p13m, p21m, p22m, p23m, p31m, p32m, p33m;


    double a[12][6];
    double mgl[12][3];
    double ngl[12][3];
    double norm_m;
    double norm_n;
    double rngl[3],rmgl[3];
    double sgl[12][6];
    double rnglm[3],rmglm[3];

    double *sig_eff, *pl_eff;
    double avg_eff_pl;
