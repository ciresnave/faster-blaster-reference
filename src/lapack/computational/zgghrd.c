/* ZGGHRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgghrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgghrd_(char * compq, char * compz, int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * info) {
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

/* zgghrd: C alias for Fortran-convention zgghrd_ */
FBR_EXPORT void zgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * info) {
    zgghrd_(compq, compz, n, ilo, ihi, a, lda, b, ldb, q, ldq, z, ldz, info);
}
