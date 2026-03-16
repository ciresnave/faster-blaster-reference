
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

extern void zgtsvx_(char *fact, char *trans, integer *n, integer *
	nrhs, doublecomplex *dl, doublecomplex *d__, doublecomplex *du, 
	doublecomplex *dlf, doublecomplex *df, doublecomplex *duf, 
	doublecomplex *du2, integer *ipiv, doublecomplex *b, integer *ldb, 
	doublecomplex *x, integer *ldx, doublereal *rcond, doublereal *ferr, 
	doublereal *berr, doublecomplex *work, doublereal *rwork, integer *
	info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static integer n[2001] = {0};
    static integer nrhs[2001] = {0};
    static doublecomplex dl[2001] = {0};
    static doublecomplex d__[2001] = {0};
    static doublecomplex du[2001] = {0};
    static doublecomplex dlf[2001] = {0};
    static doublecomplex df[2001] = {0};
    static doublecomplex duf[2001] = {0};
    static doublecomplex du2[2001] = {0};
    static integer ipiv[2001] = {0};
    static doublecomplex b[2001] = {0};
    static integer ldb[2001] = {0};
    static doublecomplex x[2001] = {0};
    static integer ldx[2001] = {0};
    static doublereal rcond[2001] = {0};
    static doublereal ferr[2001] = {0};
    static doublereal berr[2001] = {0};
    static doublecomplex work[2001] = {0};
    static doublereal rwork[2001] = {0};
    static integer info[2001] = {0};
    zgtsvx_(fact, trans, n, nrhs, dl, d__, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info);
    printf("zgtsvx passed\n");
    return 0;
}
