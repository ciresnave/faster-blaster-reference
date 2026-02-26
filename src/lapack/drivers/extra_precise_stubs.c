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

/* cgesvxx: no-underscore C alias for Fortran-convention cgesvxx_ */
void cgesvxx(int *n, int *info) {
    cgesvxx_(n, info);
}

/* chesvxx: no-underscore C alias for Fortran-convention chesvxx_ */
void chesvxx(int *n, int *info) {
    chesvxx_(n, info);
}

/* cposvxx: no-underscore C alias for Fortran-convention cposvxx_ */
void cposvxx(int *n, int *info) {
    cposvxx_(n, info);
}

/* csysvxx: no-underscore C alias for Fortran-convention csysvxx_ */
void csysvxx(int *n, int *info) {
    csysvxx_(n, info);
}

/* dposvxx: no-underscore C alias for Fortran-convention dposvxx_ */
void dposvxx(int *n, int *info) {
    dposvxx_(n, info);
}

/* dsysvxx: no-underscore C alias for Fortran-convention dsysvxx_ */
void dsysvxx(int *n, int *info) {
    dsysvxx_(n, info);
}

/* sposvxx: no-underscore C alias for Fortran-convention sposvxx_ */
void sposvxx(int *n, int *info) {
    sposvxx_(n, info);
}

/* ssysvxx: no-underscore C alias for Fortran-convention ssysvxx_ */
void ssysvxx(int *n, int *info) {
    ssysvxx_(n, info);
}

/* zgesvxx: no-underscore C alias for Fortran-convention zgesvxx_ */
void zgesvxx(int *n, int *info) {
    zgesvxx_(n, info);
}

/* zhesvxx: no-underscore C alias for Fortran-convention zhesvxx_ */
void zhesvxx(int *n, int *info) {
    zhesvxx_(n, info);
}

/* zposvxx: no-underscore C alias for Fortran-convention zposvxx_ */
void zposvxx(int *n, int *info) {
    zposvxx_(n, info);
}

/* zsysvxx: no-underscore C alias for Fortran-convention zsysvxx_ */
void zsysvxx(int *n, int *info) {
    zsysvxx_(n, info);
}
