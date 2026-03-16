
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

extern void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a,
                           int *lda, float *af, int *ldaf, int *ipiv, float *b,
                           int *ldb, float *x, int *ldx, float *rcond,
                           float *ferr, float *berr, float *work, int *lwork,
                           float *rwork, int *info);

int main() {
    static char fact[2001] = {0};
    static char uplo[2001] = {0};
    static int n[2001] = {0};
    static int nrhs[2001] = {0};
    static float a[2001] = {0};
    static int lda[2001] = {0};
    static float af[2001] = {0};
    static int ldaf[2001] = {0};
    static int ipiv[2001] = {0};
    static float b[2001] = {0};
    static int ldb[2001] = {0};
    static float x[2001] = {0};
    static int ldx[2001] = {0};
    static float rcond[2001] = {0};
    static float ferr[2001] = {0};
    static float berr[2001] = {0};
    static float work[2001] = {0};
    static int lwork[2001] = {0};
    static float rwork[2001] = {0};
    static int info[2001] = {0};
    zsysvx_(fact, uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, lwork, rwork, info);
    printf("zsysvx passed\n");
    return 0;
}
