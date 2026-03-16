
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

extern void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             float *ab, int *ldab, float *afb, int *ldafb, int *ipiv,
             char *equed, float *r_vec, float *c_vec, float *b, int *ldb,
             float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static int n[2001] = {0};
    static int kl[2001] = {0};
    static int ku[2001] = {0};
    static int nrhs[2001] = {0};
    static float ab[2001] = {0};
    static int ldab[2001] = {0};
    static float afb[2001] = {0};
    static int ldafb[2001] = {0};
    static int ipiv[2001] = {0};
    static char equed[2001] = {0};
    static float r_vec[2001] = {0};
    static float c_vec[2001] = {0};
    static float b[2001] = {0};
    static int ldb[2001] = {0};
    static float x[2001] = {0};
    static int ldx[2001] = {0};
    static float rcond[2001] = {0};
    static float ferr[2001] = {0};
    static float berr[2001] = {0};
    static float work[2001] = {0};
    static int iwork[2001] = {0};
    static int info[2001] = {0};
    sgbsvx_(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r_vec, c_vec, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info);
    printf("sgbsvx passed\n");
    return 0;
}
