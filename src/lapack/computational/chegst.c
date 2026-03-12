/* CHEGST: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* chegst_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void chegst_(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info) {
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

/* chegst: C alias for Fortran-convention chegst_ */
FBR_EXPORT void chegst(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info) {
    chegst_(itype, uplo, n, a, lda, b, ldb, info);
}
