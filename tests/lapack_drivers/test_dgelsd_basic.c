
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

extern void dgelsd_(integer *m, integer *n, integer *nrhs, 
	doublereal *a, integer *lda, doublereal *b, integer *ldb, doublereal *
	s, doublereal *rcond, integer *rank, doublereal *work, integer *lwork,
	 integer *iwork, integer *info);

int main() {
    static integer m[2001] = {0};
    static integer n[2001] = {0};
    static integer nrhs[2001] = {0};
    static doublereal a[2001] = {0};
    static integer lda[2001] = {0};
    static doublereal b[2001] = {0};
    static integer ldb[2001] = {0};
    static doublereal s[2001] = {0};
    static doublereal rcond[2001] = {0};
    static integer rank[2001] = {0};
    static doublereal work[2001] = {0};
    static integer lwork[2001] = {0};
    static integer iwork[2001] = {0};
    static integer info[2001] = {0};
    dgelsd_(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info);
    printf("dgelsd passed\n");
    return 0;
}
