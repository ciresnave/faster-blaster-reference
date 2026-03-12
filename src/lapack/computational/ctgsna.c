/* CTGSNA: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgsna_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgsna_(char * job, char * howmny, int * select, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, const float _Complex * vl, int * ldvl, const float _Complex * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float _Complex * work, int * lwork, int * iwork, int * info) {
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

/* ctgsna: C alias for Fortran-convention ctgsna_ */
FBR_EXPORT void ctgsna(char * job, char * howmny, int * select, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, const float _Complex * vl, int * ldvl, const float _Complex * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float _Complex * work, int * lwork, int * iwork, int * info) {
    ctgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
