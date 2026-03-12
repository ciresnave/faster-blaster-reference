/* SGGHRD: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sgghrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sgghrd_(char * compq, char * compz, int * n, int * ilo, int * ihi, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * info) {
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

/* sgghrd: C alias for Fortran-convention sgghrd_ */
FBR_EXPORT void sgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * info) {
    sgghrd_(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info);
}
