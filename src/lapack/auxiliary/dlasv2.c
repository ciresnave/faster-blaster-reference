/**
 * @file dlasv2.c
 * @brief DLASV2 - Compute SVD of 2x2 upper triangular matrix (double)
 *
 * Computes the singular value decomposition of a 2-by-2 upper triangular matrix:
 *   [ cs  -sn ] [  f  g  ] [ csr  snr ] = [ ssmax     0   ]
 *   [ sn   cs ] [  0  h  ] [-snr  csr ]   [     0  ssmin  ]
 */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax,
                        double *snr, double *csr, double *sn, double *cs) {
    double fv = *f, gv = *g, hv = *h;
    double ft = fv, fa = fabs(fv);
    double gt = gv, ga = fabs(gv);
    double ht = hv, ha = fabs(hv);

    int pmax = 1;
    int swap = (ha > fa);
    if (swap) {
        pmax = 3;
        ft = hv; fa = ha;
        ht = fv; ha = fabs(fv);
    }

    if (ga == 0.0) {
        *ssmin = ha;
        *ssmax = fa;
        *csr = 1.0; *snr = 0.0;
        *cs = 1.0;  *sn = 0.0;
    } else {
        int gasmal = 1;
        if (ga > fa) {
            pmax = 2;
            if (fa / ga < DBL_EPSILON) {
                gasmal = 0;
                *ssmax = ga;
                if (ha > 1.0) {
                    *ssmin = fa / (ga / ha);
                } else {
                    *ssmin = (fa / ga) * ha;
                }
                *csr = 1.0; *snr = ht / gt;
                *cs = 1.0;  *sn = fv / gv;
            }
        }
        if (gasmal) {
            double d = fa - ha;
            double l = (d == fa) ? 1.0 : d / fa;
            double m = gt / ft;
            double t = 2.0 - l;
            double mm = m * m;
            double tt = t * t;
            double s = sqrt(tt + mm);
            double r = (l == 0.0) ? fabs(m) : sqrt(l * l + mm);
            double a = 0.5 * (s + r);
            *ssmin = ha / a;
            *ssmax = fa * a;
            if (mm == 0.0) {
                t = (l == 0.0)
                    ? (ft > 0 ? 2.0 : -2.0) * (gt > 0 ? 1.0 : -1.0)
                    : (gt / d) + (m / t);
            } else {
                t = (m / (s + t)) + (m / (r + l));
            }
            l = sqrt(t * t + 4.0);
            *csr = 2.0 / l;
            *snr = t / l;
            *cs = (*csr + (*snr) * m) / a;
            *sn = (ht / ft) * (*snr) / a;
        }
    }

    if (swap) {
        double tmp;
        tmp = *cs; *cs = *sn; *sn = tmp;
        tmp = *csr; *csr = *snr; *snr = tmp;
    } else if (pmax == 2) {
        double tmp = *cs;
        *cs = -*sn; *sn = tmp;
        tmp = *csr; *csr = *snr; *snr = -tmp;
    }
}

/* dlasv2: no-underscore C alias */
FBR_EXPORT void dlasv2(double *f, double *g, double *h, double *ssmin, double *ssmax,
            double *snr, double *csr, double *sn, double *cs) {
    dlasv2_(f, g, h, ssmin, ssmax, snr, csr, sn, cs);
}
