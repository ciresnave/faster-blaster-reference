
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

extern void dgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs,
                                      const double *dl, const double *d, const double *du, double *dlf, double *df,
                                      double *duf, double *du2, int *ipiv, const double *B, const int *ldb, double *X,
                                      const int *ldx, double *rcond, double *ferr, double *berr, double *work,
                                      int *iwork, int *info);

int main() {
    static const char fact[2001] = {0};
    static const char trans[2001] = {0};
    static const int n[2001] = {0};
    static const int nrhs[2001] = {0};
    static const double dl[2001] = {0};
    static const double d[2001] = {0};
    static const double du[2001] = {0};
    static double dlf[2001] = {0};
    static double df[2001] = {0};
    static double duf[2001] = {0};
    static double du2[2001] = {0};
    static int ipiv[2001] = {0};
    static const double B[2001] = {0};
    static const int ldb[2001] = {0};
    static double X[2001] = {0};
    static const int ldx[2001] = {0};
    static double rcond[2001] = {0};
    static double ferr[2001] = {0};
    static double berr[2001] = {0};
    static double work[2001] = {0};
    static int iwork[2001] = {0};
    static int info[2001] = {0};
    dgtsvx_(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, B, ldb, X, ldx, rcond, ferr, berr, work, iwork, info);
    printf("dgtsvx passed\n");
    return 0;
}
