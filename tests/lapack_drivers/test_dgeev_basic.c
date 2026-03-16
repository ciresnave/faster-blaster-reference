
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

extern void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *A,
                          const int *lda, double *wr, double *wi, double *VL, const int *ldvl,
                          double *VR, const int *ldvr, double *work, const int *lwork, int *info);

int main() {
    static const char jobvl[2001] = {0};
    static const char jobvr[2001] = {0};
    static const int n[2001] = {0};
    static double A[2001] = {0};
    static const int lda[2001] = {0};
    static double wr[2001] = {0};
    static double wi[2001] = {0};
    static double VL[2001] = {0};
    static const int ldvl[2001] = {0};
    static double VR[2001] = {0};
    static const int ldvr[2001] = {0};
    static double work[2001] = {0};
    static const int lwork[2001] = {0};
    static int info[2001] = {0};
    dgeev_(jobvl, jobvr, n, A, lda, wr, wi, VL, ldvl, VR, ldvr, work, lwork, info);
    printf("dgeev passed\n");
    return 0;
}
