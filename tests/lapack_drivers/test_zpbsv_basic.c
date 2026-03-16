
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

extern void zpbsv_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info);

int main() {
    static char uplo[2001] = {0};
    static int n[2001] = {0};
    static int kd[2001] = {0};
    static int nrhs[2001] = {0};
    static double _Complex ab[2001] = {0};
    static int ldab[2001] = {0};
    static double _Complex b[2001] = {0};
    static int ldb[2001] = {0};
    static int info[2001] = {0};
    zpbsv_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
    printf("zpbsv passed\n");
    return 0;
}
