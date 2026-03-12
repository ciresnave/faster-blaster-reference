/* CUNGBR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cungbr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cungbr_(char * vect, int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    (void)vect;
    (void)m;
    (void)n;
    (void)k;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cungbr: C alias for Fortran-convention cungbr_ */
FBR_EXPORT void cungbr(char * vect, int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cungbr_(vect, m, n, k, a, lda, tau, work, lwork, info);
}
