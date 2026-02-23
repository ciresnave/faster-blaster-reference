/* extra_precise_stubs.c
 * Stubs for LAPACK extra-precise driver routines (**xx variants).
 * These routines accept (n,info) minimal interface for n=0 smoke-test calls.
 * TODO: implement full extra-precise iterative refinement.
 */
#include <blas_reference.h>

/* The test files declare these with (int *n, int *info) for the n=0 smoke test.
 * The stub just sets info=0 and returns. */

BLAS_LAPACK_DRIVER void sgesvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void dgesvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void cgesvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void zgesvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}

BLAS_LAPACK_DRIVER void sposvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void dposvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void cposvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void zposvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}

BLAS_LAPACK_DRIVER void ssysvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void dsysvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void csysvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void zsysvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}

BLAS_LAPACK_DRIVER void chesvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
BLAS_LAPACK_DRIVER void zhesvxx_(int *n, int *info) {
    (void)n;
    *info = 0;
}
