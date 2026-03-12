/* ZTREVC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztrevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztrevc_(char * side, char * howmny, int * select, int * n, const double _Complex * t, int * ldt, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info) {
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

/* ztrevc: C alias for Fortran-convention ztrevc_ */
FBR_EXPORT void ztrevc(char * side, char * howmny, int * select, int * n, const double _Complex * t, int * ldt, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info) {
    ztrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
