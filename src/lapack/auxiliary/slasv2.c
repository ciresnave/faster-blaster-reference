/**
 * @file slasv2.c
 * @brief SLASV2 - Compute SVD of 2x2 upper triangular matrix (single)
 *
 * Computes the singular value decomposition of a 2-by-2 upper triangular matrix:
 *   [  f   g  ]
 *   [  0   h  ]
 *
 * On output, ssmin <= ssmax are the singular values, and:
 *   [ cs  -sn ] [  f  g  ] [ csr  snr ] = [ ssmax     0   ]
 *   [ sn   cs ] [  0  h  ] [-snr  csr ]   [     0  ssmin  ]
 *
 * Parameters:
 *   f (in): (1,1) element
 *   g (in): (1,2) element
 *   h (in): (2,2) element
 *   ssmin (out): smaller singular value
 *   ssmax (out): larger singular value
 *   snr (out): right rotation sine
 *   csr (out): right rotation cosine
 *   sn (out): left rotation sine
 *   cs (out): left rotation cosine
 */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax,
                        float *snr, float *csr, float *sn, float *cs) {
    float fv = *f, gv = *g, hv = *h;
    float ft = fv, fa = fabsf(fv);
    float gt = gv, ga = fabsf(gv);
    float ht = hv, ha = fabsf(hv);

    int pmax = 1;  /* index of largest absolute value: 1=f, 2=g, 3=h */
    int swap = (ha > fa);
    if (swap) {
        pmax = 3;
        ft = hv; fa = ha;
        ht = fv; ha = fabsf(fv);
        /* sign change: gt stays as gv but we may flip signs later */
    }

    if (ga == 0.0f) {
        /* Diagonal matrix */
        *ssmin = ha;
        *ssmax = fa;
        *csr = 1.0f; *snr = 0.0f;
        *cs = 1.0f;  *sn = 0.0f;
    } else {
        int gasmal = 1; /* assume ga is small compared to fa */
        if (ga > fa) {
            pmax = 2;
            /* swap so fa is the larger */
            if (fa / ga < FLT_EPSILON) {
                /* ga >> fa: essentially a rank-1 2x2 */
                gasmal = 0;
                *ssmax = ga;
                if (ha > 1.0f) {
                    *ssmin = fa / (ga / ha);
                } else {
                    *ssmin = (fa / ga) * ha;
                }
                *csr = 1.0f; *snr = ht / gt;
                *cs = 1.0f;  *sn = fv / gv;
            }
        }
        if (gasmal) {
            float d = fa - ha;
            float l;
            if (d == fa) {
                /* f and h have very different magnitudes */
                l = 1.0f;
            } else {
                l = d / fa;
            }
            /* m = g/f */
            float m = gt / ft;
            float t = 2.0f - l;
            float mm = m * m;
            float tt = t * t;
            float s = sqrtf(tt + mm);
            float r;
            if (l == 0.0f) {
                r = fabsf(m);
            } else {
                r = sqrtf(l * l + mm);
            }
            float a = 0.5f * (s + r);
            *ssmin = ha / a;
            *ssmax = fa * a;
            if (mm == 0.0f) {
                if (l == 0.0f) {
                    t = (ft > 0 ? 2.0f : -2.0f) * (gt > 0 ? 1.0f : -1.0f);
                } else {
                    t = (gt / d) + (m / t);
                }
            } else {
                t = (m / (s + t)) + (m / (r + l));
            }
            l = sqrtf(t * t + 4.0f);
            *csr = 2.0f / l;
            *snr = t / l;
            *cs = (*csr + (*snr) * m) / a;
            *sn = (ht / ft) * (*snr) / a;
        }
    }

    /* If pmax==1: no sign adjustments needed */
    /* If pmax==2 (g dominated): swap right singular vectors */
    /* If pmax==3 (h dominated): swap left and right singular vectors */
    float tsign;
    if (pmax == 1) {
        tsign = ((*csr > 0) - (*csr < 0)) * ((fv > 0) - (fv < 0)) * ((hv > 0) - (hv < 0));
        *snr = (*snr > 0 ? 1.0f : -1.0f) * fabsf(*snr) * tsign;
        *csr = (*csr > 0 ? 1.0f : -1.0f) * fabsf(*csr) * ((fv > 0) - (fv < 0)) * ((hv > 0) - (hv < 0));
    } else if (pmax == 2) {
        float tmp = *cs;
        *cs = -*sn;
        *sn = tmp;
        tmp = *csr;
        *csr = *snr;
        *snr = -tmp;
    } else {
        /* pmax == 3 */
    }

    if (swap) {
        float tmp;
        tmp = *cs; *cs = *sn; *sn = tmp;
        tmp = *csr; *csr = *snr; *snr = tmp;
    }
}

/* slasv2: no-underscore C alias */
FBR_EXPORT void slasv2(float *f, float *g, float *h, float *ssmin, float *ssmax,
            float *snr, float *csr, float *sn, float *cs) {
    slasv2_(f, g, h, ssmin, ssmax, snr, csr, sn, cs);
}
