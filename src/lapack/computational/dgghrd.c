/* DGGHRD: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dgghrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dgghrd_(char * compq, char * compz, int * n, int * ilo, int * ihi, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * info) {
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

/* dgghrd: C alias for Fortran-convention dgghrd_ */
FBR_EXPORT void dgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * info) {
    dgghrd_(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info);
}
