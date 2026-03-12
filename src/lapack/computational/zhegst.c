/* ZHEGST: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zhegst_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zhegst_(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info) {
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

/* zhegst: C alias for Fortran-convention zhegst_ */
FBR_EXPORT void zhegst(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info) {
    zhegst_(itype, uplo, n, a, lda, b, ldb, info);
}
