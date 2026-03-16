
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

extern void zgesdd_(const char *jobz, int *m, int *n,
    double _Complex *a, int *lda, double *s,
    double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);

int main() {
    static const char jobz[2001] = {0};
    static int m[2001] = {0};
    static int n[2001] = {0};
    static double _Complex a[2001] = {0};
    static int lda[2001] = {0};
    static double s[2001] = {0};
    static double _Complex u[2001] = {0};
    static int ldu[2001] = {0};
    static double _Complex vt[2001] = {0};
    static int ldvt[2001] = {0};
    static double _Complex work[2001] = {0};
    static int lwork[2001] = {0};
    static double rwork[2001] = {0};
    static int iwork[2001] = {0};
    static int info[2001] = {0};
    zgesdd_(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info);
    printf("zgesdd passed\n");
    return 0;
}
