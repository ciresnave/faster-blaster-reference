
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

extern void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
             double_complex *a, int *lda, double_complex *af, int *ldaf,
             char *equed, double *s,
             double_complex *b, int *ldb, double_complex *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double_complex *work, double *rwork, int *info);

int main() {
    static const char fact[2001] = {0};
    static const char uplo[2001] = {0};
    static int n[2001] = {0};
    static int nrhs[2001] = {0};
    static double_complex a[2001] = {0};
    static int lda[2001] = {0};
    static double_complex af[2001] = {0};
    static int ldaf[2001] = {0};
    static char equed[2001] = {0};
    static double s[2001] = {0};
    static double_complex b[2001] = {0};
    static int ldb[2001] = {0};
    static double_complex x[2001] = {0};
    static int ldx[2001] = {0};
    static double rcond[2001] = {0};
    static double ferr[2001] = {0};
    static double berr[2001] = {0};
    static double_complex work[2001] = {0};
    static double rwork[2001] = {0};
    static int info[2001] = {0};
    zposvx_(fact, uplo, n, nrhs, a, lda, af, ldaf, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info);
    printf("zposvx passed\n");
    return 0;
}
