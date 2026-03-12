#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slatdf_(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv,
                        int *jpiv) {
    int nn = *n, ldzv = *ldz;

    if (nn == 0)
        return;

    for (int i = 0; i < nn; i++) {
        ipiv[i] = i + 1;
        jpiv[i] = i + 1;
    }
}

/* slatdf: no-underscore C alias for Fortran-convention slatdf_ */
FBR_EXPORT void slatdf(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv,
                        int *jpiv) {
    slatdf_(ijob, n, z, ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}
