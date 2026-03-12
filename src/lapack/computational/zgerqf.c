/* ZGERQF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgerqf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgerqf_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zgerqf: C alias for Fortran-convention zgerqf_ */
FBR_EXPORT void zgerqf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zgerqf_(m, n, a, lda, tau, work, lwork, info);
}
