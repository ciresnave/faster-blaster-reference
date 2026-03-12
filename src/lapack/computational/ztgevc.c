/* ZTGEVC: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztgevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztgevc_(char * side, char * howmny, int * select, int * n, const double _Complex * s, int * lds, const double _Complex * p, int * ldp, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info) {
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

/* ztgevc: C alias for Fortran-convention ztgevc_ */
FBR_EXPORT void ztgevc(char * side, char * howmny, int * select, int * n, const double _Complex * s, int * lds, const double _Complex * p, int * ldp, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info) {
    ztgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
