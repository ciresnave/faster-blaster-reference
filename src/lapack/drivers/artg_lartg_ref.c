#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/* Givens rotations: lartg_ref and latg1_ref — extracted from householder_givens_ref.c */

/* SLARTG - Generate Givens rotation (single precision) */
FBR_EXPORT void slartg_ref(float f, float g, float *cs, float *sn, float *r) {
    /* Generate Givens rotation such that [cs sn] [f]   [r]
     *                                     [-sn cs] [g] = [0]
     */
    float f_abs = fabsf(f);
    float g_abs = fabsf(g);
    float scale;
    
    if (g_abs == 0.0f) {
        *cs = 1.0f;
        *sn = 0.0f;
        *r = f;
    } else if (f_abs == 0.0f) {
        *cs = 0.0f;
        *sn = (g >= 0.0f) ? 1.0f : -1.0f;
        *r = g_abs;
    } else if (f_abs > g_abs) {
        /* |f| > |g|: use scaling to avoid overflow */
        float t = g_abs / f_abs;
        scale = sqrtf(1.0f + t * t);
        *r = f * scale;
        *cs = 1.0f / scale;
        *sn = (f >= 0.0f) ? t / scale : -t / scale;
        if (f < 0.0f) *sn = -(*sn);
    } else {
        /* |g| >= |f| */
        float t = f_abs / g_abs;
        scale = sqrtf(1.0f + t * t);
        *r = g * scale;
        *cs = t / scale;
        *sn = (g >= 0.0f) ? 1.0f : -1.0f;
    }
}

/* DLARTG - Generate Givens rotation (double precision) */
FBR_EXPORT void dlartg_ref(double f, double g, double *cs, double *sn, double *r) {
    /* Generate Givens rotation such that [cs sn] [f]   [r]
     *                                     [-sn cs] [g] = [0]
     */
    double f_abs = fabs(f);
    double g_abs = fabs(g);
    double scale;
    
    if (g_abs == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
        *r = f;
    } else if (f_abs == 0.0) {
        *cs = 0.0;
        *sn = (g >= 0.0) ? 1.0 : -1.0;
        *r = g_abs;
    } else if (f_abs > g_abs) {
        /* |f| > |g|: use scaling to avoid overflow */
        double t = g_abs / f_abs;
        scale = sqrt(1.0 + t * t);
        *r = f * scale;
        *cs = 1.0 / scale;
        *sn = (f >= 0.0) ? t / scale : -t / scale;
        if (f < 0.0) *sn = -(*sn);
    } else {
        /* |g| >= |f| */
        double t = f_abs / g_abs;
        scale = sqrt(1.0 + t * t);
        *r = g * scale;
        *cs = t / scale;
        *sn = (g >= 0.0) ? 1.0 : -1.0;
    }
}

/* CLARTG - Generate Givens rotation complex single (Phase 5b) */
FBR_EXPORT void clartg_ref(float _Complex f, float _Complex g, float *cs, float _Complex *sn, float _Complex *r) {
    /* Phase 5b: Complex Givens rotation - Deferred */
}

/* ZLARTG - Generate Givens rotation complex double (Phase 5b) */
FBR_EXPORT void zlartg_ref(double _Complex f, double _Complex g, double *cs, double _Complex *sn, double _Complex *r) {
    /* Phase 5b: Complex Givens rotation - Deferred */
}

/* SLATG1 - Generate Givens rotation (single precision) */
FBR_EXPORT void slatg1_ref(float f, float g, float *cs, float *sn) {
    /* Simple Givens rotation without scaling (single precision) */
    float r = sqrtf(f*f + g*g);
    if (r == 0.0f) {
        *cs = 1.0f;
        *sn = 0.0f;
    } else {
        *cs = f / r;
        *sn = g / r;
    }
}

/* DLATG1 - Generate Givens rotation (double precision) */
FBR_EXPORT void dlatg1_ref(double f, double g, double *cs, double *sn) {
    /* Simple Givens rotation without scaling (double precision) */
    double r = sqrt(f*f + g*g);
    if (r == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
    } else {
        *cs = f / r;
        *sn = g / r;
    }
}

/* CLATG1 - Generate Givens rotation complex single (Phase 5b) */
FBR_EXPORT void clatg1_ref(float _Complex f, float _Complex g, float *cs, float _Complex *sn) {
    /* Phase 5b: Complex Givens rotation - Deferred */
}

/* ZLATG1 - Generate Givens rotation complex double (Phase 5b) */
FBR_EXPORT void zlatg1_ref(double _Complex f, double _Complex g, double *cs, double _Complex *sn) {
    /* Phase 5b: Complex Givens rotation - Deferred */
}

