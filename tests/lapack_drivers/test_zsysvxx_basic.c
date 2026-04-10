
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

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

extern void zsysvxx_(char *fact, char *uplo, integer *n, integer *
	nrhs, doublecomplex *a, integer *lda, doublecomplex *af, integer *
	ldaf, integer *ipiv, char *equed, doublereal *s, doublecomplex *b, 
	integer *ldb, doublecomplex *x, integer *ldx, doublereal *rcond, 
	doublereal *rpvgrw, doublereal *berr, integer *n_err_bnds__, 
	doublereal *err_bnds_norm__, doublereal *err_bnds_comp__, integer *
	nparams, doublereal *params, doublecomplex *work, doublereal *rwork, 
	integer *info);

int main() {
    char fact = 'N';
    char uplo = 'U';
    integer n = 1;
    integer nrhs = 1;
    integer lda = 1;
    integer ldaf = 1;
    integer ldb = 1;
    integer ldx = 1;
    integer ipiv[1] = {0};
    char equed = 'N';
    doublereal s[1] = {1.0};
    doublecomplex a[1] = {{2.0, 0.0}};
    doublecomplex af[1] = {{0.0, 0.0}};
    doublecomplex b[1] = {{10.0, 0.0}};
    doublecomplex x[1] = {{0.0, 0.0}};
    doublereal rcond = -1.0;
    doublereal rpvgrw = -1.0;
    doublereal berr[1] = {-1.0};
    integer n_err_bnds = 1;
    doublereal err_bnds_norm[1] = {0.0};
    doublereal err_bnds_comp[1] = {0.0};
    integer nparams = 0;
    doublereal params[1] = {0.0};
    doublecomplex work[32] = {0};
    doublereal rwork[32] = {0.0};
    integer info = -1;

    zsysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
             &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

    if (info != 0 || fabs(x[0].r - 5.0) > 1.0e-12 || fabs(x[0].i) > 1.0e-12) {
        fprintf(stderr, "zsysvxx failed: info=%d x=(%lf,%lf)\n", (int)info, x[0].r, x[0].i);
        return 1;
    }

    printf("zsysvxx passed\n");
    return 0;
}
