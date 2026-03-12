/* CTGSJA: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgsja_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float _Complex * a, int * lda, float _Complex * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float _Complex * u, int * ldu, float _Complex * v, int * ldv, float _Complex * q, int * ldq, float _Complex * work, int * ncycle, int * info) {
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

/* ctgsja: C alias for Fortran-convention ctgsja_ */
FBR_EXPORT void ctgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float _Complex * a, int * lda, float _Complex * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float _Complex * u, int * ldu, float _Complex * v, int * ldv, float _Complex * q, int * ldq, float _Complex * work, int * ncycle, int * info) {
    ctgsja_(jobu, jobv, jobq, m, p, n, k, l, a, lda, b, ldb, tola, tolb, alpha, beta, u, ldu, v, ldv, q, ldq, work, ncycle, info);
}
