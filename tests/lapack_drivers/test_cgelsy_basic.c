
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

extern void cgelsy_(int *m, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    int *jpvt, float _Complex *rcond, int *rank,
    float _Complex *work, int *lwork, int *info);

int main() {
    static int m[2001] = {0};
    static int n[2001] = {0};
    static int nrhs[2001] = {0};
    static float _Complex a[2001] = {0};
    static int lda[2001] = {0};
    static float _Complex b[2001] = {0};
    static int ldb[2001] = {0};
    static int jpvt[2001] = {0};
    static float _Complex rcond[2001] = {0};
    static int rank[2001] = {0};
    static float _Complex work[2001] = {0};
    static int lwork[2001] = {0};
    static int info[2001] = {0};
    cgelsy_(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
    printf("cgelsy passed\n");
    return 0;
}
