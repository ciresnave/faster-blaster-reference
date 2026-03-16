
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

extern void zggevx_(char *balanc, char *jobvl, char *jobvr, char *
	sense, integer *n, doublecomplex *a, integer *lda, doublecomplex *b, 
	integer *ldb, doublecomplex *alpha, doublecomplex *beta, 
	doublecomplex *vl, integer *ldvl, doublecomplex *vr, integer *ldvr, 
	integer *ilo, integer *ihi, doublereal *lscale, doublereal *rscale, 
	doublereal *abnrm, doublereal *bbnrm, doublereal *rconde, doublereal *
	rcondv, doublecomplex *work, integer *lwork, doublereal *rwork, 
	integer *iwork, logical *bwork, integer *info);

int main() {
    static char balanc[2001] = {0};
    static char jobvl[2001] = {0};
    static char jobvr[2001] = {0};
    static char sense[2001] = {0};
    static integer n[2001] = {0};
    static doublecomplex a[2001] = {0};
    static integer lda[2001] = {0};
    static doublecomplex b[2001] = {0};
    static integer ldb[2001] = {0};
    static doublecomplex alpha[2001] = {0};
    static doublecomplex beta[2001] = {0};
    static doublecomplex vl[2001] = {0};
    static integer ldvl[2001] = {0};
    static doublecomplex vr[2001] = {0};
    static integer ldvr[2001] = {0};
    static integer ilo[2001] = {0};
    static integer ihi[2001] = {0};
    static doublereal lscale[2001] = {0};
    static doublereal rscale[2001] = {0};
    static doublereal abnrm[2001] = {0};
    static doublereal bbnrm[2001] = {0};
    static doublereal rconde[2001] = {0};
    static doublereal rcondv[2001] = {0};
    static doublecomplex work[2001] = {0};
    static integer lwork[2001] = {0};
    static doublereal rwork[2001] = {0};
    static integer iwork[2001] = {0};
    static logical bwork[2001] = {0};
    static integer info[2001] = {0};
    zggevx_(balanc, jobvl, jobvr, sense, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, ilo, ihi, lscale, rscale, abnrm, bbnrm, rconde, rcondv, work, lwork, rwork, iwork, bwork, info);
    printf("zggevx passed\n");
    return 0;
}
