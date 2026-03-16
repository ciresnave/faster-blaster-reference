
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

extern void zsysv_(const char *uplo, int *n, int *nrhs,
            double_complex *a, int *lda, int *ipiv,
            double_complex *b, int *ldb,
            double_complex *work, int *lwork, int *info);

int main() {
    static const char uplo[2001] = {0};
    static int n[2001] = {0};
    static int nrhs[2001] = {0};
    static double_complex a[2001] = {0};
    static int lda[2001] = {0};
    static int ipiv[2001] = {0};
    static double_complex b[2001] = {0};
    static int ldb[2001] = {0};
    static double_complex work[2001] = {0};
    static int lwork[2001] = {0};
    static int info[2001] = {0};
    zsysv_(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info);
    printf("zsysv passed\n");
    return 0;
}
