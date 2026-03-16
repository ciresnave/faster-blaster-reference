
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

extern void cggsvd3_(char *jobu, char *jobv, char *jobq, integer *m, 
	integer *n, integer *p, integer *k, integer *l, complex *a, integer *
	lda, complex *b, integer *ldb, real *alpha, real *beta, complex *u, 
	integer *ldu, complex *v, integer *ldv, complex *q, integer *ldq, 
	complex *work, integer *lwork, real *rwork, integer *iwork, integer *
	info);

int main() {
    static char jobu[2001] = {0};
    static char jobv[2001] = {0};
    static char jobq[2001] = {0};
    static integer m[2001] = {0};
    static integer n[2001] = {0};
    static integer p[2001] = {0};
    static integer k[2001] = {0};
    static integer l[2001] = {0};
    static complex a[2001] = {0};
    static integer lda[2001] = {0};
    static complex b[2001] = {0};
    static integer ldb[2001] = {0};
    static real alpha[2001] = {0};
    static real beta[2001] = {0};
    static complex u[2001] = {0};
    static integer ldu[2001] = {0};
    static complex v[2001] = {0};
    static integer ldv[2001] = {0};
    static complex q[2001] = {0};
    static integer ldq[2001] = {0};
    static complex work[2001] = {0};
    static integer lwork[2001] = {0};
    static real rwork[2001] = {0};
    static integer iwork[2001] = {0};
    static integer info[2001] = {0};
    cggsvd3_(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, rwork, iwork, info);
    printf("cggsvd3 passed\n");
    return 0;
}
