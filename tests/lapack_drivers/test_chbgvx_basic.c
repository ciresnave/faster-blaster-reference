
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

extern void chbgvx_(char *jobz, char *range, char *uplo, integer *n, 
	integer *ka, integer *kb, complex *ab, integer *ldab, complex *bb, 
	integer *ldbb, complex *q, integer *ldq, real *vl, real *vu, integer *
	il, integer *iu, real *abstol, integer *m, real *w, complex *z__, 
	integer *ldz, complex *work, real *rwork, integer *iwork, integer *
	ifail, integer *info);

int main() {
    static char jobz[2001] = {0};
    static char range[2001] = {0};
    static char uplo[2001] = {0};
    static integer n[2001] = {0};
    static integer ka[2001] = {0};
    static integer kb[2001] = {0};
    static complex ab[2001] = {0};
    static integer ldab[2001] = {0};
    static complex bb[2001] = {0};
    static integer ldbb[2001] = {0};
    static complex q[2001] = {0};
    static integer ldq[2001] = {0};
    static real vl[2001] = {0};
    static real vu[2001] = {0};
    static integer il[2001] = {0};
    static integer iu[2001] = {0};
    static real abstol[2001] = {0};
    static integer m[2001] = {0};
    static real w[2001] = {0};
    static complex z__[2001] = {0};
    static integer ldz[2001] = {0};
    static complex work[2001] = {0};
    static real rwork[2001] = {0};
    static integer iwork[2001] = {0};
    static integer ifail[2001] = {0};
    static integer info[2001] = {0};
    chbgvx_(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, z__, ldz, work, rwork, iwork, ifail, info);
    printf("chbgvx passed\n");
    return 0;
}
