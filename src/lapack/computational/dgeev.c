/* dgeev - Eigenvalue decomposition */
#include <stddef.h>
#include <blas_reference.h>

LAPACK_KERNEL void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *A, const int *lda, double *wr, double *wi, double *VL, const int *ldvl, double *VR, const int *ldvr, double *work, const int *lwork, int *info)
{
    (void)jobvl; (void)jobvr; (void)n; (void)A; (void)lda; (void)wr; (void)wi; (void)VL; (void)ldvl; (void)VR; (void)ldvr; (void)work; (void)lwork;
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}
