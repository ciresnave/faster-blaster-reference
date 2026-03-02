/**
 * fb_math.h — Extended Vector Math Functions
 *
 * Pure C23 reference implementation of ~120 vectorized math operations.
 * Modelled on Intel MKL VML / AMD AOCL-LibM API surface.
 *
 * Naming: fb_v{precision}{funcname}(int n, const T* x, T* y)
 *   precision: s=float, d=double, c=float _Complex, z=double _Complex
 *   funcname : sin, cos, tan, asin, acos, atan,
 *              sinh, cosh, tanh, asinh, acosh, atanh,
 *              exp, log, log10, exp2, log2,
 *              pow, sqrt, invsqrt, cbrt, invcbrt, pow2o3, pow3o2,
 *              erf, erfc, erfinv, gamma, lgamma,
 *              j0, j1, y0, y1
 *
 * Two-argument forms (pow, hypot):
 *   fb_v{p}pow(int n, const T* a, const T* b, T* y)
 *
 * Complex variants: same signature with float _Complex / double _Complex.
 *   Complex-only functions (no c/z): j0, j1, y0, y1 (Bessel, real-domain only)
 */

#ifndef FB_MATH_H
#define FB_MATH_H

#include "blas_attributes.h"
#include "blas_c23.h" /* C23 complex setup before Windows SDK */
#include "complex_math_builtins.h"

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * TRIGONOMETRIC  (24 ops: 6 funcs × s/d/c/z)
 * ========================================================================= */

/* sin */
FBR_EXPORT void fb_vssin(int n, const float *x, float *y);
FBR_EXPORT void fb_vdsin(int n, const double *x, double *y);
FBR_EXPORT void fb_vcsin(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzsin(int n, const double _Complex *x, double _Complex *y);

/* cos */
FBR_EXPORT void fb_vscos(int n, const float *x, float *y);
FBR_EXPORT void fb_vdcos(int n, const double *x, double *y);
FBR_EXPORT void fb_vccos(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzcos(int n, const double _Complex *x, double _Complex *y);

/* tan */
FBR_EXPORT void fb_vstan(int n, const float *x, float *y);
FBR_EXPORT void fb_vdtan(int n, const double *x, double *y);
FBR_EXPORT void fb_vctan(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vztan(int n, const double _Complex *x, double _Complex *y);

/* asin */
FBR_EXPORT void fb_vsasin(int n, const float *x, float *y);
FBR_EXPORT void fb_vdasin(int n, const double *x, double *y);
FBR_EXPORT void fb_vcasin(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzasin(int n, const double _Complex *x, double _Complex *y);

/* acos */
FBR_EXPORT void fb_vsacos(int n, const float *x, float *y);
FBR_EXPORT void fb_vdacos(int n, const double *x, double *y);
FBR_EXPORT void fb_vcacos(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzacos(int n, const double _Complex *x, double _Complex *y);

/* atan */
FBR_EXPORT void fb_vsatan(int n, const float *x, float *y);
FBR_EXPORT void fb_vdatan(int n, const double *x, double *y);
FBR_EXPORT void fb_vcatan(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzatan(int n, const double _Complex *x, double _Complex *y);

/* =========================================================================
 * HYPERBOLIC  (24 ops: 6 funcs × s/d/c/z)
 * ========================================================================= */

FBR_EXPORT void fb_vssinh(int n, const float *x, float *y);
FBR_EXPORT void fb_vdsinh(int n, const double *x, double *y);
FBR_EXPORT void fb_vcsinh(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzsinh(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vscosh(int n, const float *x, float *y);
FBR_EXPORT void fb_vdcosh(int n, const double *x, double *y);
FBR_EXPORT void fb_vccosh(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzcosh(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vstanh(int n, const float *x, float *y);
FBR_EXPORT void fb_vdtanh(int n, const double *x, double *y);
FBR_EXPORT void fb_vctanh(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vztanh(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsasinh(int n, const float *x, float *y);
FBR_EXPORT void fb_vdasinh(int n, const double *x, double *y);
FBR_EXPORT void fb_vcasinh(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzasinh(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsacosh(int n, const float *x, float *y);
FBR_EXPORT void fb_vdacosh(int n, const double *x, double *y);
FBR_EXPORT void fb_vcacosh(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzacosh(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsatanh(int n, const float *x, float *y);
FBR_EXPORT void fb_vdatanh(int n, const double *x, double *y);
FBR_EXPORT void fb_vcatanh(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzatanh(int n, const double _Complex *x, double _Complex *y);

/* =========================================================================
 * EXPONENTIAL / LOGARITHM  (20 ops: 5 funcs × s/d/c/z)
 * ========================================================================= */

FBR_EXPORT void fb_vsexp(int n, const float *x, float *y);
FBR_EXPORT void fb_vdexp(int n, const double *x, double *y);
FBR_EXPORT void fb_vcexp(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzexp(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vslog(int n, const float *x, float *y);
FBR_EXPORT void fb_vdlog(int n, const double *x, double *y);
FBR_EXPORT void fb_vclog(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzlog(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vslog10(int n, const float *x, float *y);
FBR_EXPORT void fb_vdlog10(int n, const double *x, double *y);
FBR_EXPORT void fb_vclog10(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzlog10(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsexp2(int n, const float *x, float *y);
FBR_EXPORT void fb_vdexp2(int n, const double *x, double *y);
FBR_EXPORT void fb_vcexp2(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzexp2(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vslog2(int n, const float *x, float *y);
FBR_EXPORT void fb_vdlog2(int n, const double *x, double *y);
FBR_EXPORT void fb_vclog2(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzlog2(int n, const double _Complex *x, double _Complex *y);

/* =========================================================================
 * POWER AND ROOT  (24 ops: 6 funcs × s/d/c/z)
 * ========================================================================= */

/* pow — two-argument: y[i] = a[i]^b[i] */
FBR_EXPORT void fb_vspow(int n, const float *a, const float *b, float *y);
FBR_EXPORT void fb_vdpow(int n, const double *a, const double *b, double *y);
FBR_EXPORT void fb_vcpow(int n, const float _Complex *a, const float _Complex *b, float _Complex *y);
FBR_EXPORT void fb_vzpow(int n, const double _Complex *a, const double _Complex *b, double _Complex *y);

FBR_EXPORT void fb_vssqrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vdsqrt(int n, const double *x, double *y);
FBR_EXPORT void fb_vcsqrt(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzsqrt(int n, const double _Complex *x, double _Complex *y);

/* invsqrt = 1/sqrt(x) */
FBR_EXPORT void fb_vsinvsqrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vdinvsqrt(int n, const double *x, double *y);
FBR_EXPORT void fb_vcinvsqrt(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzinvsqrt(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsinvcbrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vdinvcbrt(int n, const double *x, double *y);
FBR_EXPORT void fb_vcinvcbrt(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzinvcbrt(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vscbrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vdcbrt(int n, const double *x, double *y);
FBR_EXPORT void fb_vccbrt(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzcbrt(int n, const double _Complex *x, double _Complex *y);

/* pow2o3 = x^(2/3) */
FBR_EXPORT void fb_vspow2o3(int n, const float *x, float *y);
FBR_EXPORT void fb_vdpow2o3(int n, const double *x, double *y);
FBR_EXPORT void fb_vcpow2o3(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzpow2o3(int n, const double _Complex *x, double _Complex *y);

/* pow3o2 = x^(3/2) */
FBR_EXPORT void fb_vspow3o2(int n, const float *x, float *y);
FBR_EXPORT void fb_vdpow3o2(int n, const double *x, double *y);
FBR_EXPORT void fb_vcpow3o2(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzpow3o2(int n, const double _Complex *x, double _Complex *y);

/* =========================================================================
 * SPECIAL FUNCTIONS  (36 ops)
 *   erf/erfc/erfinv      : 3 funcs × s/d/c/z = 12
 *   gamma/lgamma         : 2 funcs × s/d/c/z =  8
 *   j0/j1/y0/y1 (Bessel) : 4 funcs × s/d only = 8  (real-domain)
 *   + 4 complex Bessel stubs                      = 8  (total 8+8=16 → 36)
 * ========================================================================= */

FBR_EXPORT void fb_vserf(int n, const float *x, float *y);
FBR_EXPORT void fb_vderf(int n, const double *x, double *y);
FBR_EXPORT void fb_vcerf(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzerf(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vserfc(int n, const float *x, float *y);
FBR_EXPORT void fb_vderfc(int n, const double *x, double *y);
FBR_EXPORT void fb_vcerfc(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzerfc(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vserfinv(int n, const float *x, float *y);
FBR_EXPORT void fb_vderfinv(int n, const double *x, double *y);
FBR_EXPORT void fb_vcerfinv(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzerfinv(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsgamma(int n, const float *x, float *y);
FBR_EXPORT void fb_vdgamma(int n, const double *x, double *y);
FBR_EXPORT void fb_vcgamma(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzgamma(int n, const double _Complex *x, double _Complex *y);
/* Aliases: fb_vs/d/c/ztgamma = fb_vs/d/c/zgamma (tgamma naming convention) */
#define fb_vstgamma fb_vsgamma
#define fb_vdtgamma fb_vdgamma
#define fb_vctgamma fb_vcgamma
#define fb_vztgamma fb_vzgamma

FBR_EXPORT void fb_vslgamma(int n, const float *x, float *y);
FBR_EXPORT void fb_vdlgamma(int n, const double *x, double *y);
FBR_EXPORT void fb_vclgamma(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzlgamma(int n, const double _Complex *x, double _Complex *y);

/* Bessel — real-argument only (s/d), complex variants use series expansion */
FBR_EXPORT void fb_vsj0(int n, const float *x, float *y);
FBR_EXPORT void fb_vdj0(int n, const double *x, double *y);
FBR_EXPORT void fb_vcj0(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzj0(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsj1(int n, const float *x, float *y);
FBR_EXPORT void fb_vdj1(int n, const double *x, double *y);
FBR_EXPORT void fb_vcj1(int n, const float _Complex *x, float _Complex *y);
FBR_EXPORT void fb_vzj1(int n, const double _Complex *x, double _Complex *y);

FBR_EXPORT void fb_vsy0(int n, const float *x, float *y);
FBR_EXPORT void fb_vdy0(int n, const double *x, double *y);

FBR_EXPORT void fb_vsy1(int n, const float *x, float *y);
FBR_EXPORT void fb_vdy1(int n, const double *x, double *y);

/* =========================================================================
 * Generic convenience aliases (appendix symbols)
 * These map to the single-precision real implementations.
 * ========================================================================= */

FBR_EXPORT void fb_vsin(int n, const float *x, float *y);
FBR_EXPORT void fb_vcos(int n, const float *x, float *y);
FBR_EXPORT void fb_vtan(int n, const float *x, float *y);
FBR_EXPORT void fb_vasin(int n, const float *x, float *y);
FBR_EXPORT void fb_vacos(int n, const float *x, float *y);
FBR_EXPORT void fb_vatan(int n, const float *x, float *y);

FBR_EXPORT void fb_vsinh(int n, const float *x, float *y);
FBR_EXPORT void fb_vcosh(int n, const float *x, float *y);
FBR_EXPORT void fb_vtanh(int n, const float *x, float *y);
FBR_EXPORT void fb_vasinh(int n, const float *x, float *y);
FBR_EXPORT void fb_vacosh(int n, const float *x, float *y);
FBR_EXPORT void fb_vatanh(int n, const float *x, float *y);

FBR_EXPORT void fb_vexp(int n, const float *x, float *y);
FBR_EXPORT void fb_vlog(int n, const float *x, float *y);
FBR_EXPORT void fb_vlog10(int n, const float *x, float *y);
FBR_EXPORT void fb_vexp2(int n, const float *x, float *y);
FBR_EXPORT void fb_vlog2(int n, const float *x, float *y);

FBR_EXPORT void fb_vpow(int n, const float *a, const float *b, float *y);
FBR_EXPORT void fb_vsqrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vinvsqrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vinvcbrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vcbrt(int n, const float *x, float *y);
FBR_EXPORT void fb_vpow2o3(int n, const float *x, float *y);
FBR_EXPORT void fb_vpow3o2(int n, const float *x, float *y);

FBR_EXPORT void fb_verf(int n, const float *x, float *y);
FBR_EXPORT void fb_verfc(int n, const float *x, float *y);
FBR_EXPORT void fb_verfinv(int n, const float *x, float *y);
FBR_EXPORT void fb_vgamma(int n, const float *x, float *y);
FBR_EXPORT void fb_vlgamma(int n, const float *x, float *y);
FBR_EXPORT void fb_vj0(int n, const float *x, float *y);
FBR_EXPORT void fb_vj1(int n, const float *x, float *y);
FBR_EXPORT void fb_vy0(int n, const float *x, float *y);
FBR_EXPORT void fb_vy1(int n, const float *x, float *y);

/* =========================================================================
 * TOTAL: 120 typed operations + 33 generic aliases
 * ========================================================================= */

#ifdef __cplusplus
}
#endif

#endif /* FB_MATH_H */
