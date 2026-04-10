/**
 * @file lapack_computational_cblas_wrappers.c
 * @brief Formerly contained cblas_* wrappers for computational operations.
 *
 * All cblas_* wrappers have been removed per project convention:
 * LAPACK operations export only Fortran-style *_ names.
 * faster-blaster generates cblas_* wrappers at DLL load time via conv_thunks.c.
 */