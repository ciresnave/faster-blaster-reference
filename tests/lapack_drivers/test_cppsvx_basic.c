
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

extern void cppsvx_(char *fact, char *uplo, integer *n, integer *
	nrhs, complex *ap, complex *afp, char *equed, real *s, complex *b, 
	integer *ldb, complex *x, integer *ldx, real *rcond, real *ferr, real 
	*berr, complex *work, real *rwork, integer *info);

int main() {
    static char fact[2001] = {0};
    static char uplo[2001] = {0};
    static integer n[2001] = {0};
    static integer nrhs[2001] = {0};
    static complex ap[2001] = {0};
    static complex afp[2001] = {0};
    static char equed[2001] = {0};
    static real s[2001] = {0};
    static complex b[2001] = {0};
    static integer ldb[2001] = {0};
    static complex x[2001] = {0};
    static integer ldx[2001] = {0};
    static real rcond[2001] = {0};
    static real ferr[2001] = {0};
    static real berr[2001] = {0};
    static complex work[2001] = {0};
    static real rwork[2001] = {0};
    static integer info[2001] = {0};
    cppsvx_(fact, uplo, n, nrhs, ap, afp, equed, s, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info);
    printf("cppsvx passed\n");
    return 0;
}
