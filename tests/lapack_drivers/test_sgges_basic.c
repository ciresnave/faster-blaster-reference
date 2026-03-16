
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

extern void sgges_(char *jobvsl, char *jobvsr, char *sort, logical 
	(*selctg)(real*,real*,real*), integer *n, real *a, integer *lda, real *b, integer *ldb, 
	integer *sdim, real *alphar, real *alphai, real *beta, real *vsl, 
	integer *ldvsl, real *vsr, integer *ldvsr, real *work, integer *lwork,
	 logical *bwork, integer *info);

int main() {
    static char jobvsl[2001] = {0};
    static char jobvsr[2001] = {0};
    static char sort[2001] = {0};
    void* selctg = NULL;
    static integer n[2001] = {0};
    static real a[2001] = {0};
    static integer lda[2001] = {0};
    static real b[2001] = {0};
    static integer ldb[2001] = {0};
    static integer sdim[2001] = {0};
    static real alphar[2001] = {0};
    static real alphai[2001] = {0};
    static real beta[2001] = {0};
    static real vsl[2001] = {0};
    static integer ldvsl[2001] = {0};
    static real vsr[2001] = {0};
    static integer ldvsr[2001] = {0};
    static real work[2001] = {0};
    static integer lwork[2001] = {0};
    static logical bwork[2001] = {0};
    static integer info[2001] = {0};
    sgges_(jobvsl, jobvsr, sort, selctg, n, a, lda, b, ldb, sdim, alphar, alphai, beta, vsl, ldvsl, vsr, ldvsr, work, lwork, bwork, info);
    printf("sgges passed\n");
    return 0;
}
