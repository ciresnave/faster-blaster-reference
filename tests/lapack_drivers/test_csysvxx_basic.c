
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

extern void csysvxx_(char *fact, char *uplo, integer *n, integer *
	nrhs, complex *a, integer *lda, complex *af, integer *ldaf, integer *
	ipiv, char *equed, real *s, complex *b, integer *ldb, complex *x, 
	integer *ldx, real *rcond, real *rpvgrw, real *berr, integer *
	n_err_bnds__, real *err_bnds_norm__, real *err_bnds_comp__, integer *
	nparams, real *params, complex *work, real *rwork, integer *info);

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
    real s[1] = {1.0F};
    complex a[1] = {{2.0F, 0.0F}};
    complex af[1] = {{0.0F, 0.0F}};
    complex b[1] = {{10.0F, 0.0F}};
    complex x[1] = {{0.0F, 0.0F}};
    real rcond = -1.0F;
    real rpvgrw = -1.0F;
    real berr[1] = {-1.0F};
    integer n_err_bnds = 1;
    real err_bnds_norm[1] = {0.0F};
    real err_bnds_comp[1] = {0.0F};
    integer nparams = 0;
    real params[1] = {0.0F};
    complex work[32] = {0};
    real rwork[32] = {0.0F};
    integer info = -1;

    csysvxx_(&fact, &uplo, &n, &nrhs, a, &lda, af, &ldaf, ipiv, &equed, s, b, &ldb, x, &ldx, &rcond, &rpvgrw, berr,
             &n_err_bnds, err_bnds_norm, err_bnds_comp, &nparams, params, work, rwork, &info);

    if (info != 0 || fabsf(x[0].r - 5.0F) > 1.0e-5F || fabsf(x[0].i) > 1.0e-5F) {
        fprintf(stderr, "csysvxx failed: info=%d x=(%f,%f)\n", (int)info, x[0].r, x[0].i);
        return 1;
    }

    printf("csysvxx passed\n");
    return 0;
}
