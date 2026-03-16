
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

extern void zgglse_(integer *m, integer *n, integer *p, 
	doublecomplex *a, integer *lda, doublecomplex *b, integer *ldb, 
	doublecomplex *c__, doublecomplex *d__, doublecomplex *x, 
	doublecomplex *work, integer *lwork, integer *info);

int main() {
    static integer m[2001] = {0};
    static integer n[2001] = {0};
    static integer p[2001] = {0};
    static doublecomplex a[2001] = {0};
    static integer lda[2001] = {0};
    static doublecomplex b[2001] = {0};
    static integer ldb[2001] = {0};
    static doublecomplex c__[2001] = {0};
    static doublecomplex d__[2001] = {0};
    static doublecomplex x[2001] = {0};
    static doublecomplex work[2001] = {0};
    static integer lwork[2001] = {0};
    static integer info[2001] = {0};
    zgglse_(m, n, p, a, lda, b, ldb, c__, d__, x, work, lwork, info);
    printf("zgglse passed\n");
    return 0;
}
