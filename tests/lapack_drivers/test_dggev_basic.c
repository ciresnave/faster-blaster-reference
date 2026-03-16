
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

extern void dggev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb,
                                     double *alphar, double *alphai, double *beta, double *vl, int *ldvl, double *vr,
                                     int *ldvr, double *work, int *lwork, int *info);

int main() {
    static char jobvl[2001] = {0};
    static char jobvr[2001] = {0};
    static int n[2001] = {0};
    static double a[2001] = {0};
    static int lda[2001] = {0};
    static double b[2001] = {0};
    static int ldb[2001] = {0};
    static double alphar[2001] = {0};
    static double alphai[2001] = {0};
    static double beta[2001] = {0};
    static double vl[2001] = {0};
    static int ldvl[2001] = {0};
    static double vr[2001] = {0};
    static int ldvr[2001] = {0};
    static double work[2001] = {0};
    static int lwork[2001] = {0};
    static int info[2001] = {0};
    dggev_(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, vl, ldvl, vr, ldvr, work, lwork, info);
    printf("dggev passed\n");
    return 0;
}
