/**
 * @file precision_types.c
 * @brief Implementation of precision type queries and utilities
 *
 * Phase 0 Day 3: Precision Infrastructure Implementation
 */

#include "fbr_export.h"
#include "faster-blaster/precision_types.h"
#include <stdio.h>
#include <string.h>

/* ============================================================================
 * PRECISION SIZE QUERY
 * ============================================================================ */

FBR_EXPORT size_t fb_precision_size(fb_precision_t prec) {
    switch (prec) {
    case FB_PRECISION_FLOAT:
        return sizeof(float);
    case FB_PRECISION_DOUBLE:
        return sizeof(double);
    case FB_PRECISION_COMPLEX_FLOAT:
        return sizeof(float) * 2;
    case FB_PRECISION_COMPLEX_DOUBLE:
        return sizeof(double) * 2;
    case FB_PRECISION_ARBITRARY:
        return 0; /* Variable size based on MPFR precision */
    default:
        return 0;
    }
}

/* ============================================================================
 * PRECISION NAME QUERY
 * ============================================================================ */

const char *fb_precision_name(fb_precision_t prec) {
    switch (prec) {
    case FB_PRECISION_FLOAT:
        return "float";
    case FB_PRECISION_DOUBLE:
        return "double";
    case FB_PRECISION_COMPLEX_FLOAT:
        return "complex float";
    case FB_PRECISION_COMPLEX_DOUBLE:
        return "complex double";
    case FB_PRECISION_ARBITRARY:
        return "arbitrary (MPFR)";
    default:
        return "unknown";
    }
}

/* ============================================================================
 * COMPLEX TYPE CHECK
 * ============================================================================ */

FBR_EXPORT int fb_precision_is_complex(fb_precision_t prec) {
    return (prec == FB_PRECISION_COMPLEX_FLOAT || prec == FB_PRECISION_COMPLEX_DOUBLE);
}

/* ============================================================================
 * BASE PRECISION (FOR COMPLEX TYPES)
 * ============================================================================ */

FBR_EXPORT fb_precision_t fb_precision_base(fb_precision_t prec) {
    switch (prec) {
    case FB_PRECISION_COMPLEX_FLOAT:
        return FB_PRECISION_FLOAT;
    case FB_PRECISION_COMPLEX_DOUBLE:
        return FB_PRECISION_DOUBLE;
    default:
        return prec;
    }
}

