/* ZTGSNA: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgsna_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgsna_(char * job, char * howmny, int * select, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, const double _Complex * vl, int * ldvl, const double _Complex * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double _Complex * work, int * lwork, int * iwork, int * info) {
    (void)job;
    (void)howmny;
    (void)select;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)vl;
    (void)ldvl;
    (void)vr;
    (void)ldvr;
    (void)s;
    (void)dif;
    (void)mm;
    (void)m;
    (void)work;
    (void)lwork;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ztgsna: C alias for Fortran-convention ztgsna_ */
FBR_EXPORT void ztgsna(char * job, char * howmny, int * select, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, const double _Complex * vl, int * ldvl, const double _Complex * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double _Complex * work, int * lwork, int * iwork, int * info) {
    ztgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
