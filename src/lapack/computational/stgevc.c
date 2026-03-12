/* STGEVC: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stgevc_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stgevc_(char * side, char * howmny, int * select, int * n, const float * s, int * lds, const float * p, int * ldp, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info) {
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

/* stgevc: C alias for Fortran-convention stgevc_ */
FBR_EXPORT void stgevc(char * side, char * howmny, int * select, int * n, const float * s, int * lds, const float * p, int * ldp, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info) {
    stgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}
