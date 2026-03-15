#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatdf_(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv,
                        int *jpiv) {
    int nn = *n, ldzv = *ldz;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        ipiv[i] = i + 1;
        jpiv[i] = i + 1;
    }
}

/* dlatdf: no-underscore C alias for Fortran-convention dlatdf_ */
FBR_EXPORT void dlatdf(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv,
                        int *jpiv) {
    dlatdf_(ijob, n, z, ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}
