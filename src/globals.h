/*
 * globals.h - shared state for the 3D elastic inhomogeneity solver.
 *
 * The solver treats a single spherical precipitate (cubic elastic
 * constants C11p/C12p/C44p) embedded in an infinite matrix (C11m/C12m/C44m)
 * on a periodic grid, subjected to a dilatational eigenstrain "epszero"
 * (the lattice misfit between the two phases). It solves for the resulting
 * displacement/strain/stress field with the Moulinec-Suquet FFT iterative
 * scheme (reference medium = average of matrix and precipitate stiffness).
 */
#ifndef GLOBALS_H
#define GLOBALS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <fftw3.h>

#define PI acos(-1.0)
#define TOLERANCE 1.0e-15
#define RE 0
#define IM 1

/* grid */
extern int nx, ny, nz;
extern double dx, dy, dz;
extern double dkx, dky, dkz;
extern double sizescale;

/* FFTW plans (forward p_up / backward p_dn, shared by every FFT call) */
extern fftw_plan p_up, p_dn;
extern unsigned fftw_flag;

/* order parameter marking the precipitate: 1 inside, 0 in the matrix */
extern double *phi;
extern double ppt_size;

/* cubic elastic constants (Pa): m = matrix, p = precipitate */
extern double C11m, C12m, C44m;
extern double C11p, C12p, C44p;

/* reference-medium (average) and contrast (heterogeneity) cubic constants */
extern double Chom11, Chom12, Chom44;
extern double Chet11, Chet12, Chet44;

/* eigenstrain (misfit strain) and externally applied homogeneous strain */
extern double epszero;
extern double hom_strain_v[6];

/*
 * Target macroscopic (volume-average) stress, Voigt notation (Pa). If any
 * of the normal components [0..2] are nonzero, elastic_solver() solves for
 * the macroscopic strain that produces this average stress (via the
 * homogenized stiffness of the microstructure) instead of using
 * hom_strain_v[0..2] directly - see elastic_solver.c. Shear components
 * [3..5] are currently read but not solved for; leave them at 0.
 */
extern double sigappl_v[6];

/*
 * Macroscopic boundary condition, from the optional last input line
 * "load_mode strain|stress":
 *   LOAD_AUTO   (line absent) stress control iff any sigappl_v != 0
 *   LOAD_STRAIN prescribed average strain hom_strain_v
 *   LOAD_STRESS prescribed average stress sigappl_v (all zero = traction-free
 *               box, the condition assumed by the isolated Eshelby solution)
 */
enum { LOAD_AUTO = -1, LOAD_STRAIN = 0, LOAD_STRESS = 1 };
extern int load_mode;

/* displacement fields (current iterate / updated iterate) */
extern fftw_complex *ux, *uy, *uz;
extern fftw_complex *unewx, *unewy, *unewz;

/* strain field, Voigt notation: 0=xx 1=yy 2=zz 3=yz 4=xz 5=xy */
extern fftw_complex *str_v0, *str_v1, *str_v2, *str_v3, *str_v4, *str_v5;

#endif
