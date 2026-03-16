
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

extern void sgesvxx_(char *fact, char *trans, integer *n, integer *
	nrhs, real *a, integer *lda, real *af, integer *ldaf, integer *ipiv, 
	char *equed, real *r__, real *c__, real *b, integer *ldb, real *x, 
	integer *ldx, real *rcond, real *rpvgrw, real *berr, integer *
	n_err_bnds__, real *err_bnds_norm__, real *err_bnds_comp__, integer *
	nparams, real *params, real *work, integer *iwork, integer *info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static integer n[2001] = {0};
    static integer nrhs[2001] = {0};
    static real a[2001] = {0};
    static integer lda[2001] = {0};
    static real af[2001] = {0};
    static integer ldaf[2001] = {0};
    static integer ipiv[2001] = {0};
    static char equed[2001] = {0};
    static real r__[2001] = {0};
    static real c__[2001] = {0};
    static real b[2001] = {0};
    static integer ldb[2001] = {0};
    static real x[2001] = {0};
    static integer ldx[2001] = {0};
    static real rcond[2001] = {0};
    static real rpvgrw[2001] = {0};
    static real berr[2001] = {0};
    static integer n_err_bnds__[2001] = {0};
    static real err_bnds_norm__[2001] = {0};
    static real err_bnds_comp__[2001] = {0};
    static integer nparams[2001] = {0};
    static real params[2001] = {0};
    static real work[2001] = {0};
    static integer iwork[2001] = {0};
    static integer info[2001] = {0};
    sgesvxx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r__, c__, b, ldb, x, ldx, rcond, rpvgrw, berr, n_err_bnds__, err_bnds_norm__, err_bnds_comp__, nparams, params, work, iwork, info);
    printf("sgesvxx passed\n");
    return 0;
}
