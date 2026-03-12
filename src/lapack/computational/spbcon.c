/* SPBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* spbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void spbcon_(char * uplo, int * n, int * kd, float * ab, int * ldab, float * anorm, float * rcond, float * work, int * iwork, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* spbcon: C alias for Fortran-convention spbcon_ */
FBR_EXPORT void spbcon(char * uplo, int * n, int * kd, float * ab, int * ldab, float * anorm, float * rcond, float * work, int * iwork, int * info) {
    spbcon_(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info);
}
