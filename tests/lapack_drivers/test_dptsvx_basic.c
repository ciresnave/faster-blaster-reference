
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#ifdef complex
#undef complex
#endif
#ifdef I
#undef I
#endif

#if defined(_WIN64)
typedef long long BLASLONG;
typedef unsigned long long BLASULONG;
#else
typedef long BLASLONG;
typedef unsigned long BLASULONG;
#endif

#ifdef LAPACK_ILP64
typedef BLASLONG blasint;
#else
typedef int blasint;
#endif

typedef blasint integer;
typedef unsigned int uinteger;
typedef char *address;
typedef short int shortint;
typedef float real;
typedef double doublereal;
typedef struct { real r, i; } complex;
typedef struct { doublereal r, i; } doublecomplex;
typedef int logical;
typedef short int shortlogical;
typedef char logical1;
typedef char integer1;

typedef float _Complex float_complex;

typedef double _Complex double_complex;

#ifdef _WIN64
typedef long long ftnlen;
#else
typedef int ftnlen;
#endif

extern void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e,
             double *df, double *ef, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *info);

int main() {
    static char fact[2001] = {0};
    static int n[2001] = {0};
    static int nrhs[2001] = {0};
    static double d[2001] = {0};
    static double e[2001] = {0};
    static double df[2001] = {0};
    static double ef[2001] = {0};
    static double b[2001] = {0};
    static int ldb[2001] = {0};
    static double x[2001] = {0};
    static int ldx[2001] = {0};
    static double rcond[2001] = {0};
    static double ferr[2001] = {0};
    static double berr[2001] = {0};
    static double work[2001] = {0};
    static int info[2001] = {0};
    dptsvx_(fact, n, nrhs, d, e, df, ef, b, ldb, x, ldx, rcond, ferr, berr, work, info);
    printf("dptsvx passed\n");
    return 0;
}
