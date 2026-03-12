/* SSYGST: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* ssygst_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ssygst_(int * itype, char * uplo, int * n, float * a, int * lda, const float * b, int * ldb, int * info) {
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

/* ssygst: C alias for Fortran-convention ssygst_ */
FBR_EXPORT void ssygst(int * itype, char * uplo, int * n, float * a, int * lda, const float * b, int * ldb, int * info) {
    ssygst_(itype, uplo, n, a, lda, b, ldb, info);
}
