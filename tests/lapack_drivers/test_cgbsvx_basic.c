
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

extern void cgbsvx_(char *fact, char *trans, integer *n, integer *kl,
	 integer *ku, integer *nrhs, complex *ab, integer *ldab, complex *afb,
	 integer *ldafb, integer *ipiv, char *equed, real *r__, real *c__, 
	complex *b, integer *ldb, complex *x, integer *ldx, real *rcond, real 
	*ferr, real *berr, complex *work, real *rwork, integer *info);

int main() {
    static char fact[2001] = {0};
    static char trans[2001] = {0};
    static integer n[2001] = {0};
    static integer kl[2001] = {0};
    static integer ku[2001] = {0};
    static integer nrhs[2001] = {0};
    static complex ab[2001] = {0};
    static integer ldab[2001] = {0};
    static complex afb[2001] = {0};
    static integer ldafb[2001] = {0};
    static integer ipiv[2001] = {0};
    static char equed[2001] = {0};
    static real r__[2001] = {0};
    static real c__[2001] = {0};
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
    cgbsvx_(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, equed, r__, c__, b, ldb, x, ldx, rcond, ferr, berr, work, rwork, info);
    printf("cgbsvx passed\n");
    return 0;
}
