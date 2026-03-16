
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

extern void dsyevr_(const char *jobz, const char *range, const char *uplo,
             const int *n, double *a, const int *lda, const double *vl,
             const double *vu, const int *il, const int *iu,
             const double *abstol, int *m, double *w, double *z, const int *ldz,
             int *isuppz, double *work, const int *lwork, int *iwork,
             const int *liwork, int *info);

int main() {
    static const char jobz[2001] = {0};
    static const char range[2001] = {0};
    static const char uplo[2001] = {0};
    static const int n[2001] = {0};
    static double a[2001] = {0};
    static const int lda[2001] = {0};
    static const double vl[2001] = {0};
    static const double vu[2001] = {0};
    static const int il[2001] = {0};
    static const int iu[2001] = {0};
    static const double abstol[2001] = {0};
    static int m[2001] = {0};
    static double w[2001] = {0};
    static double z[2001] = {0};
    static const int ldz[2001] = {0};
    static int isuppz[2001] = {0};
    static double work[2001] = {0};
    static const int lwork[2001] = {0};
    static int iwork[2001] = {0};
    static const int liwork[2001] = {0};
    static int info[2001] = {0};
    dsyevr_(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, iwork, liwork, info);
    printf("dsyevr passed\n");
    return 0;
}
