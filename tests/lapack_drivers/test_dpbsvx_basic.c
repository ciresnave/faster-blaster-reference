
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

extern void dpbsvx_(char *fact, char *uplo, integer *n, integer *kd, 
	integer *nrhs, doublereal *ab, integer *ldab, doublereal *afb, 
	integer *ldafb, char *equed, doublereal *s, doublereal *b, integer *
	ldb, doublereal *x, integer *ldx, doublereal *rcond, doublereal *ferr,
	 doublereal *berr, doublereal *work, integer *iwork, integer *info);

int main() {
    static char fact[2001] = {0};
    static char uplo[2001] = {0};
    static integer n[2001] = {0};
    static integer kd[2001] = {0};
    static integer nrhs[2001] = {0};
    static doublereal ab[2001] = {0};
    static integer ldab[2001] = {0};
    static doublereal afb[2001] = {0};
    static integer ldafb[2001] = {0};
    static char equed[2001] = {0};
    static doublereal s[2001] = {0};
    static doublereal b[2001] = {0};
    static integer ldb[2001] = {0};
    static doublereal x[2001] = {0};
    static integer ldx[2001] = {0};
    static doublereal rcond[2001] = {0};
    static doublereal ferr[2001] = {0};
    static doublereal berr[2001] = {0};
    static doublereal work[2001] = {0};
    static integer iwork[2001] = {0};
    static integer info[2001] = {0};
    dpbsvx_(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info);
    printf("dpbsvx passed\n");
    return 0;
}
