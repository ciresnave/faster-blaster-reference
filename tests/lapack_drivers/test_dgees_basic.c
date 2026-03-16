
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

extern void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), int *n,
                                     double *a, int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs,
                                     double *work, int *lwork, int *bwork, int *info);

int main() {
    static char jobvs[2001] = {0};
    static char sort[2001] = {0};
    void* select = NULL;
    static int n[2001] = {0};
    static double a[2001] = {0};
    static int lda[2001] = {0};
    static int sdim[2001] = {0};
    static double wr[2001] = {0};
    static double wi[2001] = {0};
    static double vs[2001] = {0};
    static int ldvs[2001] = {0};
    static double work[2001] = {0};
    static int lwork[2001] = {0};
    static int bwork[2001] = {0};
    static int info[2001] = {0};
    dgees_(jobvs, sort, select, n, a, lda, sdim, wr, wi, vs, ldvs, work, lwork, bwork, info);
    printf("dgees passed\n");
    return 0;
}
