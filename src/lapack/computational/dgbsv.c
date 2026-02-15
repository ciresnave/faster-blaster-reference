/* dgbsv - banded linear system solver driver (double precision) */
#include "../../../include/blas_attributes.h"
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void dgbsv_(const int *n, const int *kl, const int *ku, const int *nrhs, double *AB, const int *ldab,
                          int *ipiv, double *B, const int *ldb, int *info) {
    (void)n;
    (void)kl;
    (void)ku;
    (void)nrhs;
    (void)AB;
    (void)ldab;
    (void)ipiv;
    (void)B;
    (void)ldb;
    // FIXME: Needs dgbtrf_ and dgbtrs_ implementations
    *info = -999; // Not yet implemented
}
