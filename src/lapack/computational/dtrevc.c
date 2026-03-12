/* DTREVC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtrevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtrevc_(char * side, char * howmny, int * select, int * n, const double * t, int * ldt, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info) {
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

/* dtrevc: C alias for Fortran-convention dtrevc_ */
FBR_EXPORT void dtrevc(char * side, char * howmny, int * select, int * n, const double * t, int * ldt, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info) {
    dtrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info);
}
