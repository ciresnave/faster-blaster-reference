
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

extern void zggesx_(char *jobvsl, char *jobvsr, char *sort, logical 
	(*selctg)(doublecomplex*,doublecomplex*), char *sense, integer *n,
       	doublecomplex *a, integer *lda, 
	doublecomplex *b, integer *ldb, integer *sdim, doublecomplex *alpha, 
	doublecomplex *beta, doublecomplex *vsl, integer *ldvsl, 
	doublecomplex *vsr, integer *ldvsr, doublereal *rconde, doublereal *
	rcondv, doublecomplex *work, integer *lwork, doublereal *rwork, 
	integer *iwork, integer *liwork, logical *bwork, integer *info);

int main() {
    static char jobvsl[2001] = {0};
    static char jobvsr[2001] = {0};
    static char sort[2001] = {0};
    void* selctg = NULL;
    static char sense[2001] = {0};
    static integer n[2001] = {0};
    static doublecomplex a[2001] = {0};
    static integer lda[2001] = {0};
    static doublecomplex b[2001] = {0};
    static integer ldb[2001] = {0};
    static integer sdim[2001] = {0};
    static doublecomplex alpha[2001] = {0};
    static doublecomplex beta[2001] = {0};
    static doublecomplex vsl[2001] = {0};
    static integer ldvsl[2001] = {0};
    static doublecomplex vsr[2001] = {0};
    static integer ldvsr[2001] = {0};
    static doublereal rconde[2001] = {0};
    static doublereal rcondv[2001] = {0};
    static doublecomplex work[2001] = {0};
    static integer lwork[2001] = {0};
    static doublereal rwork[2001] = {0};
    static integer iwork[2001] = {0};
    static integer liwork[2001] = {0};
    static logical bwork[2001] = {0};
    static integer info[2001] = {0};
    zggesx_(jobvsl, jobvsr, sort, selctg, sense, n, a, lda, b, ldb, sdim, alpha, beta, vsl, ldvsl, vsr, ldvsr, rconde, rcondv, work, lwork, rwork, iwork, liwork, bwork, info);
    printf("zggesx passed\n");
    return 0;
}
