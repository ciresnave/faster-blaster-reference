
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

extern void cggev_(char *jobvl, char *jobvr, integer *n, complex *a, 
	integer *lda, complex *b, integer *ldb, complex *alpha, complex *beta,
	 complex *vl, integer *ldvl, complex *vr, integer *ldvr, complex *
	work, integer *lwork, real *rwork, integer *info);

int main() {
    static char jobvl[2001] = {0};
    static char jobvr[2001] = {0};
    static integer n[2001] = {0};
    static complex a[2001] = {0};
    static integer lda[2001] = {0};
    static complex b[2001] = {0};
    static integer ldb[2001] = {0};
    static complex alpha[2001] = {0};
    static complex beta[2001] = {0};
    static complex vl[2001] = {0};
    static integer ldvl[2001] = {0};
    static complex vr[2001] = {0};
    static integer ldvr[2001] = {0};
    static complex work[2001] = {0};
    static integer lwork[2001] = {0};
    static real rwork[2001] = {0};
    static integer info[2001] = {0};
    cggev_(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
    printf("cggev passed\n");
    return 0;
}
