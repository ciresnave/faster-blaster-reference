/* ZPBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zpbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zpbcon_(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zpbcon: C alias for Fortran-convention zpbcon_ */
FBR_EXPORT void zpbcon(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info) {
    zpbcon_(uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, info);
}
