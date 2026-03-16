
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

extern void cgesvd_(char *jobu, char *jobvt, int *m, int *n,
             float_complex *a, int *lda, float *s,
             float_complex *u, int *ldu, float_complex *vt, int *ldvt,
             float_complex *work, int *lwork, int *info);

int main() {
    static char jobu[2001] = {0};
    static char jobvt[2001] = {0};
    static int m[2001] = {0};
    static int n[2001] = {0};
    static float_complex a[2001] = {0};
    static int lda[2001] = {0};
    static float s[2001] = {0};
    static float_complex u[2001] = {0};
    static int ldu[2001] = {0};
    static float_complex vt[2001] = {0};
    static int ldvt[2001] = {0};
    static float_complex work[2001] = {0};
    static int lwork[2001] = {0};
    static int info[2001] = {0};
    cgesvd_(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info);
    printf("cgesvd passed\n");
    return 0;
}
