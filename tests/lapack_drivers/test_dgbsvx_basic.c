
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

extern void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             double *ab, int *ldab, double *afb, int *ldafb, int *ipiv,
             char *equed, double *r_vec, double *c_vec, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr,
             double *work, int *iwork, int *info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static int n[2001] = {0};
    static int kl[2001] = {0};
    static int ku[2001] = {0};
    static int nrhs[2001] = {0};
    static double ab[2001] = {0};
    static int ldab[2001] = {0};
    static double afb[2001] = {0};
    static int ldafb[2001] = {0};
    static int ipiv[2001] = {0};
    static char equed[2001] = {0};
    static double r_vec[2001] = {0};
    static double c_vec[2001] = {0};
    static double b[2001] = {0};
    static int ldb[2001] = {0};
    static double x[2001] = {0};
    static int ldx[2001] = {0};
    static double rcond[2001] = {0};
    static double ferr[2001] = {0};
    static double berr[2001] = {0};
    static double work[2001] = {0};
    static int iwork[2001] = {0};
    static int info[2001] = {0};
    dgbsvx_(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r_vec, c_vec, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info);
    printf("dgbsvx passed\n");
    return 0;
}
