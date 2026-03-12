/* DTGEVC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtgevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtgevc_(char * side, char * howmny, int * select, int * n, const double * s, int * lds, const double * p, int * ldp, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info) {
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
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* dtgevc: C alias for Fortran-convention dtgevc_ */
FBR_EXPORT void dtgevc(char * side, char * howmny, int * select, int * n, const double * s, int * lds, const double * p, int * ldp, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info) {
    dtgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}
