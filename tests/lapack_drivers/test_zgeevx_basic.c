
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

extern void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr,
             const char *sense, int *n, double_complex *a, int *lda,
             double_complex *w, double_complex *vl, int *ldvl,
             double_complex *vr, int *ldvr, int *ilo, int *ihi,
             double *scale, double *abnrm, double *rconde, double *rcondv,
             double_complex *work, int *lwork, double *rwork, int *info);

int main() {
    static const char balanc[2001] = {0};
    static const char jobvl[2001] = {0};
    static const char jobvr[2001] = {0};
    static const char sense[2001] = {0};
    static int n[2001] = {0};
    static double_complex a[2001] = {0};
    static int lda[2001] = {0};
    static double_complex w[2001] = {0};
    static double_complex vl[2001] = {0};
    static int ldvl[2001] = {0};
    static double_complex vr[2001] = {0};
    static int ldvr[2001] = {0};
    static int ilo[2001] = {0};
    static int ihi[2001] = {0};
    static double scale[2001] = {0};
    static double abnrm[2001] = {0};
    static double rconde[2001] = {0};
    static double rcondv[2001] = {0};
    static double_complex work[2001] = {0};
    static int lwork[2001] = {0};
    static double rwork[2001] = {0};
    static int info[2001] = {0};
    zgeevx_(balanc, jobvl, jobvr, sense, n, a, lda, w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork, info);
    printf("zgeevx passed\n");
    return 0;
}
