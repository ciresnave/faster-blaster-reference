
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

extern void zhegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork,
    int *iwork, int *liwork, int *info);

int main() {
    static int itype[2001] = {0};
    static const char jobz[2001] = {0};
    static const char uplo[2001] = {0};
    static int n[2001] = {0};
    static double _Complex a[2001] = {0};
    static int lda[2001] = {0};
    static double _Complex b[2001] = {0};
    static int ldb[2001] = {0};
    static double w[2001] = {0};
    static double _Complex work[2001] = {0};
    static int lwork[2001] = {0};
    static double rwork[2001] = {0};
    static int lrwork[2001] = {0};
    static int iwork[2001] = {0};
    static int liwork[2001] = {0};
    static int info[2001] = {0};
    zhegvd_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info);
    printf("zhegvd passed\n");
    return 0;
}
