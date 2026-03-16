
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

extern void dstevr_(char *jobz, char *range, int *n, double *d, double *e,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z,
    int *ldz, int *isuppz, double *work, int *lwork, int *iwork, int *liwork, int *info);

int main() {
    static char jobz[2001] = {0};
    static char range[2001] = {0};
    static int n[2001] = {0};
    static double d[2001] = {0};
    static double e[2001] = {0};
    static double vl[2001] = {0};
    static double vu[2001] = {0};
    static int il[2001] = {0};
    static int iu[2001] = {0};
    static double abstol[2001] = {0};
    static int m[2001] = {0};
    static double w[2001] = {0};
    static double z[2001] = {0};
    static int ldz[2001] = {0};
    static int isuppz[2001] = {0};
    static double work[2001] = {0};
    static int lwork[2001] = {0};
    static int iwork[2001] = {0};
    static int liwork[2001] = {0};
    static int info[2001] = {0};
    dstevr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
    printf("dstevr passed\n");
    return 0;
}
