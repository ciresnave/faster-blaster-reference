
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

extern void spbsvx_(char *fact, char *uplo, integer *n, integer *kd, 
	integer *nrhs, real *ab, integer *ldab, real *afb, integer *ldafb, 
	char *equed, real *s, real *b, integer *ldb, real *x, integer *ldx, 
	real *rcond, real *ferr, real *berr, real *work, integer *iwork, 
	integer *info);

int main() {
    static char fact[2001] = {0};
    static char uplo[2001] = {0};
    static integer n[2001] = {0};
    static integer kd[2001] = {0};
    static integer nrhs[2001] = {0};
    static real ab[2001] = {0};
    static integer ldab[2001] = {0};
    static real afb[2001] = {0};
    static integer ldafb[2001] = {0};
    static char equed[2001] = {0};
    static real s[2001] = {0};
    static real b[2001] = {0};
    static integer ldb[2001] = {0};
    static real x[2001] = {0};
    static integer ldx[2001] = {0};
    static real rcond[2001] = {0};
    static real ferr[2001] = {0};
    static real berr[2001] = {0};
    static real work[2001] = {0};
    static integer iwork[2001] = {0};
    static integer info[2001] = {0};
    spbsvx_(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, iwork, info);
    printf("spbsvx passed\n");
    return 0;
}
