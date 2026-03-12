/* ZSYGST: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zsygst_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zsygst_(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info) {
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

/* zsygst: C alias for Fortran-convention zsygst_ */
FBR_EXPORT void zsygst(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info) {
    zsygst_(itype, uplo, n, a, lda, b, ldb, info);
}
