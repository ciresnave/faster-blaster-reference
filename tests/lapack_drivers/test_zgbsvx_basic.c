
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

extern void zgbsvx_(char *fact, char *trans, integer *n, integer *kl,
	 integer *ku, integer *nrhs, doublecomplex *ab, integer *ldab, 
	doublecomplex *afb, integer *ldafb, integer *ipiv, char *equed, 
	doublereal *r__, doublereal *c__, doublecomplex *b, integer *ldb, 
	doublecomplex *x, integer *ldx, doublereal *rcond, doublereal *ferr, 
	doublereal *berr, doublecomplex *work, doublereal *rwork, integer *
	info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static integer n[2001] = {0};
    static integer kl[2001] = {0};
    static integer ku[2001] = {0};
    static integer nrhs[2001] = {0};
    static doublecomplex ab[2001] = {0};
    static integer ldab[2001] = {0};
    static doublecomplex afb[2001] = {0};
    static integer ldafb[2001] = {0};
    static integer ipiv[2001] = {0};
    static char equed[2001] = {0};
    static doublereal r__[2001] = {0};
    static doublereal c__[2001] = {0};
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
    zgbsvx_(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r__, c__, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info);
    printf("zgbsvx passed\n");
    return 0;
}
