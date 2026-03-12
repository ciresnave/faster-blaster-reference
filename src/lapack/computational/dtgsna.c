/* DTGSNA: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgsna_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgsna_(char * job, char * howmny, int * select, int * n, const double * a, int * lda, const double * b, int * ldb, const double * vl, int * ldvl, const double * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double * work, int * lwork, int * iwork, int * info) {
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

/* dtgsna: C alias for Fortran-convention dtgsna_ */
FBR_EXPORT void dtgsna(char * job, char * howmny, int * select, int * n, const double * a, int * lda, const double * b, int * ldb, const double * vl, int * ldvl, const double * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double * work, int * lwork, int * iwork, int * info) {
    dtgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
