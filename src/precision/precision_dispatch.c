/**
 * @file precision_dispatch.c
 * @brief Implementation of precision dispatch infrastructure
 *
 * Phase 0 Day 3: Precision Infrastructure Implementation
 */

#include "fbr_export.h"
#include "faster-blaster/precision_dispatch.h"
#include "faster-blaster/precision_types.h"
#include <stdio.h>

/* ============================================================================
 * GLOBAL STATE
 * ============================================================================ */

static int dispatcher_initialized = 0;

/* ============================================================================
 * INITIALIZATION & CLEANUP
 * ============================================================================ */

FBR_EXPORT fb_blas_status_t fb_precision_init(void) {
    if (dispatcher_initialized) {
        return FB_SUCCESS;
    }

#ifdef USE_GMP_MPFR
    /* GMP/MPFR already initialized by static linking */
#endif

    dispatcher_initialized = 1;
    return FB_SUCCESS;
}

FBR_EXPORT fb_blas_status_t fb_precision_cleanup(void) {
    if (!dispatcher_initialized) {
        return FB_SUCCESS;
    }

    dispatcher_initialized = 0;
    return FB_SUCCESS;
}

FBR_EXPORT int fb_precision_is_initialized(void) {
    return dispatcher_initialized;
}

/* ============================================================================
 * CAPABILITY QUERIES
 * ============================================================================ */

unsigned long fb_precision_max_bits(void) {
#ifdef USE_GMP_MPFR
    return 1000000; /* Essentially unlimited, limited only by memory */
#else
    return 64; /* IEEE 754 double precision */
#endif
}

FBR_EXPORT void fb_mpfr_version(int *major, int *minor, int *patch) {
#ifdef USE_GMP_MPFR
    if (major)
        *major = MPFR_VERSION_MAJOR;
    if (minor)
        *minor = MPFR_VERSION_MINOR;
    if (patch)
        *patch = MPFR_VERSION_PATCHLEVEL;
#else
    if (major)
        *major = 0;
    if (minor)
        *minor = 0;
    if (patch)
        *patch = 0;
#endif
}

FBR_EXPORT void fb_gmp_version(int *major, int *minor, int *patch) {
#ifdef USE_GMP_MPFR
    /* GMP doesn't provide version macros like these, so use 0 as placeholder */
    /* The actual version is available at runtime via __gmp_version string */
    if (major)
        *major = 0;
    if (minor)
        *minor = 0;
    if (patch)
        *patch = 0;
#else
    if (major)
        *major = 0;
    if (minor)
        *minor = 0;
    if (patch)
        *patch = 0;
#endif
}

FBR_EXPORT int fb_precision_is_gmp_mpfr_enabled(void) {
#ifdef USE_GMP_MPFR
    return 1;
#else
    return 0;
#endif
}

