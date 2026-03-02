/*
 * vmath_api_wrappers.c — Generic alias API for appendix fb_v* symbols.
 *
 * These wrappers map generic names to existing single-precision real
 * implementations to provide stable API coverage for appendix operations.
 */
#include "fb_math.h"

/* Trigonometric aliases */
FBR_EXPORT void fb_vsin(int n, const float *x, float *y) { fb_vssin(n, x, y); }
FBR_EXPORT void fb_vcos(int n, const float *x, float *y) { fb_vscos(n, x, y); }
FBR_EXPORT void fb_vtan(int n, const float *x, float *y) { fb_vstan(n, x, y); }
FBR_EXPORT void fb_vasin(int n, const float *x, float *y) { fb_vsasin(n, x, y); }
FBR_EXPORT void fb_vacos(int n, const float *x, float *y) { fb_vsacos(n, x, y); }
FBR_EXPORT void fb_vatan(int n, const float *x, float *y) { fb_vsatan(n, x, y); }

/* Hyperbolic aliases */
FBR_EXPORT void fb_vsinh(int n, const float *x, float *y) { fb_vssinh(n, x, y); }
FBR_EXPORT void fb_vcosh(int n, const float *x, float *y) { fb_vscosh(n, x, y); }
FBR_EXPORT void fb_vtanh(int n, const float *x, float *y) { fb_vstanh(n, x, y); }
FBR_EXPORT void fb_vasinh(int n, const float *x, float *y) { fb_vsasinh(n, x, y); }
FBR_EXPORT void fb_vacosh(int n, const float *x, float *y) { fb_vsacosh(n, x, y); }
FBR_EXPORT void fb_vatanh(int n, const float *x, float *y) { fb_vsatanh(n, x, y); }

/* Exponential / logarithm aliases */
FBR_EXPORT void fb_vexp(int n, const float *x, float *y) { fb_vsexp(n, x, y); }
FBR_EXPORT void fb_vlog(int n, const float *x, float *y) { fb_vslog(n, x, y); }
FBR_EXPORT void fb_vlog10(int n, const float *x, float *y) { fb_vslog10(n, x, y); }
FBR_EXPORT void fb_vexp2(int n, const float *x, float *y) { fb_vsexp2(n, x, y); }
FBR_EXPORT void fb_vlog2(int n, const float *x, float *y) { fb_vslog2(n, x, y); }

/* Power / root aliases */
FBR_EXPORT void fb_vpow(int n, const float *a, const float *b, float *y) { fb_vspow(n, a, b, y); }
FBR_EXPORT void fb_vsqrt(int n, const float *x, float *y) { fb_vssqrt(n, x, y); }
FBR_EXPORT void fb_vinvsqrt(int n, const float *x, float *y) { fb_vsinvsqrt(n, x, y); }
FBR_EXPORT void fb_vinvcbrt(int n, const float *x, float *y) { fb_vsinvcbrt(n, x, y); }
FBR_EXPORT void fb_vcbrt(int n, const float *x, float *y) { fb_vscbrt(n, x, y); }
FBR_EXPORT void fb_vpow2o3(int n, const float *x, float *y) { fb_vspow2o3(n, x, y); }
FBR_EXPORT void fb_vpow3o2(int n, const float *x, float *y) { fb_vspow3o2(n, x, y); }

/* Special-function aliases */
FBR_EXPORT void fb_verf(int n, const float *x, float *y) { fb_vserf(n, x, y); }
FBR_EXPORT void fb_verfc(int n, const float *x, float *y) { fb_vserfc(n, x, y); }
FBR_EXPORT void fb_verfinv(int n, const float *x, float *y) { fb_vserfinv(n, x, y); }
FBR_EXPORT void fb_vgamma(int n, const float *x, float *y) { fb_vsgamma(n, x, y); }
FBR_EXPORT void fb_vlgamma(int n, const float *x, float *y) { fb_vslgamma(n, x, y); }
FBR_EXPORT void fb_vj0(int n, const float *x, float *y) { fb_vsj0(n, x, y); }
FBR_EXPORT void fb_vj1(int n, const float *x, float *y) { fb_vsj1(n, x, y); }
FBR_EXPORT void fb_vy0(int n, const float *x, float *y) { fb_vsy0(n, x, y); }
FBR_EXPORT void fb_vy1(int n, const float *x, float *y) { fb_vsy1(n, x, y); }
