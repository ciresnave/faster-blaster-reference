/* STREVC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* strevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void strevc_(char * side, char * howmny, int * select, int * n, const float * t, int * ldt, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info) {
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
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* strevc: C alias for Fortran-convention strevc_ */
FBR_EXPORT void strevc(char * side, char * howmny, int * select, int * n, const float * t, int * ldt, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info) {
    strevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info);
}
