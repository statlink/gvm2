#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>

/* R's random number generator, callable from Fortran */
void F77_SUB(gvm2start)(void) { GetRNGstate(); }
void F77_SUB(gvm2end)(void) { PutRNGstate(); }
double F77_SUB(gvm2unif)(void) { return unif_rand(); }
void F77_SUB(gvm2check)(void) {
  PutRNGstate();
  R_CheckUserInterrupt();
  GetRNGstate();
}

void F77_NAME(rgvm2f)(int *n, int *nseg, double *a, double *b, double *ya, double *yb,
                      double *k1, double *k2, double *del, double *gmax, double *x);

static const R_FortranMethodDef FortranEntries[] = {
  {"rgvm2f", (DL_FUNC) &F77_NAME(rgvm2f), 11},
  {NULL, NULL, 0}
};

void R_init_gvm2(DllInfo *dll) {
  R_registerRoutines(dll, NULL, NULL, FortranEntries, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
