/* CSYGST: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csygst_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csygst_(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info) {
    (void)itype;
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* csygst: C alias for Fortran-convention csygst_ */
FBR_EXPORT void csygst(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info) {
    csygst_(itype, uplo, n, a, lda, b, ldb, info);
}
