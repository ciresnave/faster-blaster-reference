/* ZTGSJA: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgsja_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double _Complex * a, int * lda, double _Complex * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double _Complex * u, int * ldu, double _Complex * v, int * ldv, double _Complex * q, int * ldq, double _Complex * work, int * ncycle, int * info) {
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

/* ztgsja: C alias for Fortran-convention ztgsja_ */
FBR_EXPORT void ztgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double _Complex * a, int * lda, double _Complex * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double _Complex * u, int * ldu, double _Complex * v, int * ldv, double _Complex * q, int * ldq, double _Complex * work, int * ncycle, int * info) {
    ztgsja_(jobu, jobv, jobq, m, p, n, k, l, a, lda, b, ldb, tola, tolb, alpha, beta, u, ldu, v, ldv, q, ldq, work, ncycle, info);
}
