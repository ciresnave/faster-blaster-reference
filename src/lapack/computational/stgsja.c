/* STGSJA: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgsja_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float * a, int * lda, float * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float * u, int * ldu, float * v, int * ldv, float * q, int * ldq, float * work, int * ncycle, int * info) {
    (void)jobu;
    (void)jobv;
    (void)jobq;
    (void)m;
    (void)p;
    (void)n;
    (void)k;
    (void)l;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)tola;
    (void)tolb;
    (void)alpha;
    (void)beta;
    (void)u;
    (void)ldu;
    (void)v;
    (void)ldv;
    (void)q;
    (void)ldq;
    (void)work;
    (void)ncycle;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* stgsja: C alias for Fortran-convention stgsja_ */
FBR_EXPORT void stgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float * a, int * lda, float * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float * u, int * ldu, float * v, int * ldv, float * q, int * ldq, float * work, int * ncycle, int * info) {
    stgsja_(jobu, jobv, jobq, m, p, n, k, l, a, lda, b, ldb, tola, tolb, alpha, beta, u, ldu, v, ldv, q, ldq, work, ncycle, info);
}
