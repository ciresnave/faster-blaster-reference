/* CTGEVC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctgevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctgevc_(char * side, char * howmny, int * select, int * n, const float _Complex * s, int * lds, const float _Complex * p, int * ldp, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info) {
    (void)side;
    (void)howmny;
    (void)select;
    (void)n;
    (void)s;
    (void)lds;
    (void)p;
    (void)ldp;
    (void)vl;
    (void)ldvl;
    (void)vr;
    (void)ldvr;
    (void)mm;
    (void)m;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ctgevc: C alias for Fortran-convention ctgevc_ */
FBR_EXPORT void ctgevc(char * side, char * howmny, int * select, int * n, const float _Complex * s, int * lds, const float _Complex * p, int * ldp, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info) {
    ctgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
