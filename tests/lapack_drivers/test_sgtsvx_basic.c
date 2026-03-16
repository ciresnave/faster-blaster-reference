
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

extern void sgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs,
                                      const float *dl, const float *d, const float *du, float *dlf, float *df,
                                      float *duf, float *du2, int *ipiv, const float *B, const int *ldb, float *X,
                                      const int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork,
                                      int *info);

int main() {
    static const char fact[2001] = {0};
    static const char trans[2001] = {0};
    static const int n[2001] = {0};
    static const int nrhs[2001] = {0};
    static const float dl[2001] = {0};
    static const float d[2001] = {0};
    static const float du[2001] = {0};
    static float dlf[2001] = {0};
    static float df[2001] = {0};
    static float duf[2001] = {0};
    static float du2[2001] = {0};
    static int ipiv[2001] = {0};
    static const float B[2001] = {0};
    static const int ldb[2001] = {0};
    static float X[2001] = {0};
    static const int ldx[2001] = {0};
    static float rcond[2001] = {0};
    static float ferr[2001] = {0};
    static float berr[2001] = {0};
    static float work[2001] = {0};
    static int iwork[2001] = {0};
    static int info[2001] = {0};
    sgtsvx_(fact, trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, B, ldb, X, ldx, rcond, ferr, berr, work, iwork, info);
    printf("sgtsvx passed\n");
    return 0;
}
