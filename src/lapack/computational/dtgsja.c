/* DTGSJA: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgsja_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double * a, int * lda, double * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double * u, int * ldu, double * v, int * ldv, double * q, int * ldq, double * work, int * ncycle, int * info) {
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

/* dtgsja: C alias for Fortran-convention dtgsja_ */
FBR_EXPORT void dtgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double * a, int * lda, double * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double * u, int * ldu, double * v, int * ldv, double * q, int * ldq, double * work, int * ncycle, int * info) {
    dtgsja_(jobu, jobv, jobq, m, p, n, k, l, a, lda, b, ldb, tola, tolb, alpha, beta, u, ldu, v, ldv, q, ldq, work, ncycle, info);
}
