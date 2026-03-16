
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

extern void sstevr_(char *jobz, char *range, int *n, float *d, float *e,
    float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
    int *ldz, int *isuppz, float *work, int *lwork, int *iwork, int *liwork, int *info);

int main() {
    static char jobz[2001] = {0};
    static char range[2001] = {0};
    static int n[2001] = {0};
    static float d[2001] = {0};
    static float e[2001] = {0};
    static float vl[2001] = {0};
    static float vu[2001] = {0};
    static int il[2001] = {0};
    static int iu[2001] = {0};
    static float abstol[2001] = {0};
    static int m[2001] = {0};
    static float w[2001] = {0};
    static float z[2001] = {0};
    static int ldz[2001] = {0};
    static int isuppz[2001] = {0};
    static float work[2001] = {0};
    static int lwork[2001] = {0};
    static int iwork[2001] = {0};
    static int liwork[2001] = {0};
    static int info[2001] = {0};
    sstevr_(jobz, range, n, d, e, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
    printf("sstevr passed\n");
    return 0;
}
