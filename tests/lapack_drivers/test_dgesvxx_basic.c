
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

extern void dgesvxx_(char *fact, char *trans, integer *n, integer *
	nrhs, doublereal *a, integer *lda, doublereal *af, integer *ldaf, 
	integer *ipiv, char *equed, doublereal *r__, doublereal *c__, 
	doublereal *b, integer *ldb, doublereal *x, integer *ldx, doublereal *
	rcond, doublereal *rpvgrw, doublereal *berr, integer *n_err_bnds__, 
	doublereal *err_bnds_norm__, doublereal *err_bnds_comp__, integer *
	nparams, doublereal *params, doublereal *work, integer *iwork, 
	integer *info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static integer n[2001] = {0};
    static integer nrhs[2001] = {0};
    static doublereal a[2001] = {0};
    static integer lda[2001] = {0};
    static doublereal af[2001] = {0};
    static integer ldaf[2001] = {0};
    static integer ipiv[2001] = {0};
    static char equed[2001] = {0};
    static doublereal r__[2001] = {0};
    static doublereal c__[2001] = {0};
    static doublereal b[2001] = {0};
    static integer ldb[2001] = {0};
    static doublereal x[2001] = {0};
    static integer ldx[2001] = {0};
    static doublereal rcond[2001] = {0};
    static doublereal rpvgrw[2001] = {0};
    static doublereal berr[2001] = {0};
    static integer n_err_bnds__[2001] = {0};
    static doublereal err_bnds_norm__[2001] = {0};
    static doublereal err_bnds_comp__[2001] = {0};
    static integer nparams[2001] = {0};
    static doublereal params[2001] = {0};
    static doublereal work[2001] = {0};
    static integer iwork[2001] = {0};
    static integer info[2001] = {0};
    dgesvxx_(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r__, c__, b, ldb, x, ldx, rcond, rpvgrw, berr, n_err_bnds__, err_bnds_norm__, err_bnds_comp__, nparams, params, work, iwork, info);
    printf("dgesvxx passed\n");
    return 0;
}
