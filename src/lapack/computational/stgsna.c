/* STGSNA: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgsna_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgsna_(char * job, char * howmny, int * select, int * n, const float * a, int * lda, const float * b, int * ldb, const float * vl, int * ldvl, const float * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float * work, int * lwork, int * iwork, int * info) {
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

/* stgsna: C alias for Fortran-convention stgsna_ */
FBR_EXPORT void stgsna(char * job, char * howmny, int * select, int * n, const float * a, int * lda, const float * b, int * ldb, const float * vl, int * ldvl, const float * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float * work, int * lwork, int * iwork, int * info) {
    stgsna_(job, howmny, select, n, a, lda, b, ldb, vl, ldvl, vr, ldvr, s, dif, mm, m, work, lwork, iwork, info);
}
