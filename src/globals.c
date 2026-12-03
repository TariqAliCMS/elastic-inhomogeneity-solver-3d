#include "globals.h"

int nx, ny, nz;
double dx, dy, dz;
double dkx, dky, dkz;
double sizescale;

fftw_plan p_up, p_dn;
unsigned fftw_flag;

double *phi;
double ppt_size;

double C11m, C12m, C44m;
double C11p, C12p, C44p;

double Chom11, Chom12, Chom44;
double Chet11, Chet12, Chet44;

double epszero;
double hom_strain_v[6];
double sigappl_v[6];
int load_mode = LOAD_AUTO;

fftw_complex *ux, *uy, *uz;
fftw_complex *unewx, *unewy, *unewz;

fftw_complex *str_v0, *str_v1, *str_v2, *str_v3, *str_v4, *str_v5;
