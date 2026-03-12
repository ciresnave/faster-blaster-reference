/* DPBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dpbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dpbcon_(char * uplo, int * n, int * kd, double * ab, int * ldab, double * anorm, double * rcond, double * work, int * iwork, int * info) {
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

/* dpbcon: C alias for Fortran-convention dpbcon_ */
FBR_EXPORT void dpbcon(char * uplo, int * n, int * kd, double * ab, int * ldab, double * anorm, double * rcond, double * work, int * iwork, int * info) {
    dpbcon_(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info);
}
