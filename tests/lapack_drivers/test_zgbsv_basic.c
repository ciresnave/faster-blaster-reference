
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

extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs,
            double_complex *ab, int *ldab, int *ipiv,
            double_complex *b, int *ldb, int *info);

int main() {
    static int n[2001] = {0};
    static int kl[2001] = {0};
    static int ku[2001] = {0};
    static int nrhs[2001] = {0};
    static double_complex ab[2001] = {0};
    static int ldab[2001] = {0};
    static int ipiv[2001] = {0};
    static double_complex b[2001] = {0};
    static int ldb[2001] = {0};
    static int info[2001] = {0};
    zgbsv_(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info);
    printf("zgbsv passed\n");
    return 0;
}
