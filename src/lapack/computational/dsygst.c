/* DSYGST: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dsygst_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dsygst_(int * itype, char * uplo, int * n, double * a, int * lda, const double * b, int * ldb, int * info) {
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

/* dsygst: C alias for Fortran-convention dsygst_ */
FBR_EXPORT void dsygst(int * itype, char * uplo, int * n, double * a, int * lda, const double * b, int * ldb, int * info) {
    dsygst_(itype, uplo, n, a, lda, b, ldb, info);
}
