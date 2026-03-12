/* CTREVC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctrevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctrevc_(char * side, char * howmny, int * select, int * n, const float _Complex * t, int * ldt, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info) {
    (void)side;
    (void)howmny;
    (void)select;
    (void)n;
    (void)t;
    (void)ldt;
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

/* ctrevc: C alias for Fortran-convention ctrevc_ */
FBR_EXPORT void ctrevc(char * side, char * howmny, int * select, int * n, const float _Complex * t, int * ldt, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info) {
    ctrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
