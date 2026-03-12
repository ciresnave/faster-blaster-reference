/* CGGHRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgghrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgghrd_(char * compq, char * compz, int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * info) {
    (void)compq;
    (void)compz;
    (void)n;
    (void)ilo;
    (void)ihi;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)q;
    (void)ldq;
    (void)z;
    (void)ldz;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cgghrd: C alias for Fortran-convention cgghrd_ */
FBR_EXPORT void cgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * info) {
    cgghrd_(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info);
}
