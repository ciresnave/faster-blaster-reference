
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

extern void ssbgvd_(char *jobz, char *uplo, integer *n, integer *ka, 
	integer *kb, real *ab, integer *ldab, real *bb, integer *ldbb, real *
	w, real *z__, integer *ldz, real *work, integer *lwork, integer *
	iwork, integer *liwork, integer *info);

int main() {
    static char jobz[2001] = {0};
    static char uplo[2001] = {0};
    static integer n[2001] = {0};
    static integer ka[2001] = {0};
    static integer kb[2001] = {0};
    static real ab[2001] = {0};
    static integer ldab[2001] = {0};
    static real bb[2001] = {0};
    static integer ldbb[2001] = {0};
    static real w[2001] = {0};
    static real z__[2001] = {0};
    static integer ldz[2001] = {0};
    static real work[2001] = {0};
    static integer lwork[2001] = {0};
    static integer iwork[2001] = {0};
    static integer liwork[2001] = {0};
    static integer info[2001] = {0};
    ssbgvd_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z__, ldz, work, lwork, iwork, liwork, info);
    printf("ssbgvd passed\n");
    return 0;
}
