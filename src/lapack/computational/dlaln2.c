/* dlaln2 - Solve 2×2 linear system */
#include "../../../include/blas_attributes.h"
#include <blas_reference.h>
#include <float.h>
#include <math.h>

static void fb_dlaln2_divide(double br, double bi, double cr, double ci, double *xr, double *xi) {
    double denom = (cr * cr) + (ci * ci);

    *xr = ((br * cr) + (bi * ci)) / denom;
    *xi = ((bi * cr) - (br * ci)) / denom;
}

static double fb_dlaln2_abs1_complex(double real_part, double imag_part) {
    return fabs(real_part) + fabs(imag_part);
}

static void fb_dlaln2_multiply_complex(double ar, double ai, double br, double bi, double *cr, double *ci) {
    *cr = (ar * br) - (ai * bi);
    *ci = (ar * bi) + (ai * br);
}

static void fb_dlaln2_swap_double(double *left, double *right) {
    double tmp = *left;

    *left = *right;
    *right = tmp;
}

static void fb_dlaln2_perturb_real(double *pivot, double smini) {
    if (fabs(*pivot) >= smini) {
        return;
    }

    *pivot = copysign(smini, (*pivot == 0.0) ? 1.0 : *pivot);
}

static void fb_dlaln2_perturb_complex(double *real_part, double *imag_part, double smini) {
    double magnitude = fb_dlaln2_abs1_complex(*real_part, *imag_part);

    if (magnitude >= smini) {
        return;
    }

    if (magnitude == 0.0) {
        *real_part = smini;
        *imag_part = 0.0;
        return;
    }

    *real_part *= smini / magnitude;
    *imag_part *= smini / magnitude;
}

static void fb_dlaln2_solve_real_2x2(double c11, double c12, double c21, double c22, double b1, double b2, double smini,
                                     int *info, double *x1, double *x2) {
    if (fabs(c21) > fabs(c11)) {
        fb_dlaln2_swap_double(&c11, &c21);
        fb_dlaln2_swap_double(&c12, &c22);
        fb_dlaln2_swap_double(&b1, &b2);
    }

    if (fabs(c11) < smini) {
        fb_dlaln2_perturb_real(&c11, smini);
        *info = 1;
    }

    {
        double factor = c21 / c11;

        c22 -= factor * c12;
        b2 -= factor * b1;
    }

    if (fabs(c22) < smini) {
        fb_dlaln2_perturb_real(&c22, smini);
        *info = 1;
    }

    *x2 = b2 / c22;
    *x1 = (b1 - (c12 * *x2)) / c11;
}

static void fb_dlaln2_solve_complex_2x2(double c11r, double c11i, double c12r, double c12i, double c21r, double c21i,
                                        double c22r, double c22i, double b1r, double b1i, double b2r, double b2i,
                                        double smini, int *info, double *x1r, double *x1i, double *x2r, double *x2i) {
    if (fb_dlaln2_abs1_complex(c21r, c21i) > fb_dlaln2_abs1_complex(c11r, c11i)) {
        fb_dlaln2_swap_double(&c11r, &c21r);
        fb_dlaln2_swap_double(&c11i, &c21i);
        fb_dlaln2_swap_double(&c12r, &c22r);
        fb_dlaln2_swap_double(&c12i, &c22i);
        fb_dlaln2_swap_double(&b1r, &b2r);
        fb_dlaln2_swap_double(&b1i, &b2i);
    }

    if (fb_dlaln2_abs1_complex(c11r, c11i) < smini) {
        fb_dlaln2_perturb_complex(&c11r, &c11i, smini);
        *info = 1;
    }

    {
        double factorr;
        double factori;
        double workr;
        double worki;

        fb_dlaln2_divide(c21r, c21i, c11r, c11i, &factorr, &factori);
        fb_dlaln2_multiply_complex(factorr, factori, c12r, c12i, &workr, &worki);
        c22r -= workr;
        c22i -= worki;

        fb_dlaln2_multiply_complex(factorr, factori, b1r, b1i, &workr, &worki);
        b2r -= workr;
        b2i -= worki;
    }

    if (fb_dlaln2_abs1_complex(c22r, c22i) < smini) {
        fb_dlaln2_perturb_complex(&c22r, &c22i, smini);
        *info = 1;
    }

    fb_dlaln2_divide(b2r, b2i, c22r, c22i, x2r, x2i);

    {
        double workr;
        double worki;

        fb_dlaln2_multiply_complex(c12r, c12i, *x2r, *x2i, &workr, &worki);
        b1r -= workr;
        b1i -= worki;
    }

    fb_dlaln2_divide(b1r, b1i, c11r, c11i, x1r, x1i);
}

LAPACK_KERNEL FBR_EXPORT void dlaln2_(int *ltrans, int *na, int *nw, double *smin, double *ca, double *a, int *lda,
                                      double *d1, double *d2, double *b, int *ldb, double *wr, double *wi, double *x,
                                      int *ldx, double *scale, double *xnorm, int *info) {
    int na_val = *na, nw_val = *nw, lda_val = *lda, ldb_val = *ldb, ldx_val = *ldx;
    double safe_min = 2.0 * DBL_MIN;
    double smini = (*smin > safe_min) ? *smin : safe_min;
    int transpose = (*ltrans != 0);

    if (*na < 0 || *na > 2) {
        *info = -2;
        return;
    }
    if (*nw < 1 || *nw > 2) {
        *info = -3;
        return;
    }
    if (*lda < na_val) {
        *info = -6;
        return;
    }
    if (*ldb < na_val) {
        *info = -9;
        return;
    }
    if (*ldx < na_val) {
        *info = -12;
        return;
    }

    *scale = 1.0;
    *xnorm = 0.0;
    *info = 0;

    if (na_val == 1) {
        if (nw_val == 1) {
            double csr = (*ca * a[0]) - (*wr * *d1);
            double cnorm = fabs(csr);
            double bnorm;

            if (cnorm < smini) {
                csr = smini;
                cnorm = smini;
                *info = 1;
            }

            bnorm = fabs(b[0]);
            if (cnorm < 1.0 && bnorm > 1.0 && bnorm > (1.0 / safe_min) * cnorm) {
                *scale = 1.0 / bnorm;
            }

            x[0] = (b[0] * *scale) / csr;
            *xnorm = fabs(x[0]);
            return;
        }

        if (nw_val == 2) {
            double csr = (*ca * a[0]) - (*wr * *d1);
            double csi = -(*wi) * *d1;
            double cnorm = fabs(csr) + fabs(csi);
            double bnorm = fabs(b[0]) + fabs(b[ldb_val]);

            if (cnorm < smini) {
                csr = smini;
                csi = 0.0;
                cnorm = smini;
                *info = 1;
            }

            if (cnorm < 1.0 && bnorm > 1.0 && bnorm > (1.0 / safe_min) * cnorm) {
                *scale = 1.0 / bnorm;
            }

            fb_dlaln2_divide(b[0] * *scale, b[ldb_val] * *scale, csr, csi, &x[0], &x[ldx_val]);
            *xnorm = fabs(x[0]) + fabs(x[ldx_val]);
            return;
        }
    }

    if (na_val == 2) {
        double a11 = a[0];
        double a21 = a[1];
        double a12 = a[lda_val];
        double a22 = a[lda_val + 1];
        double c11 = (*ca * a11) - (*wr * *d1);
        double c12 = *ca * (transpose ? a21 : a12);
        double c21 = *ca * (transpose ? a12 : a21);
        double c22 = (*ca * a22) - (*wr * *d2);

        if (nw_val == 1) {
            fb_dlaln2_solve_real_2x2(c11, c12, c21, c22, b[0], b[1], smini, info, &x[0], &x[1]);
            *xnorm = fmax(fabs(x[0]), fabs(x[1]));
            return;
        }

        {
            double x1r;
            double x1i;
            double x2r;
            double x2i;
            double c11i = -(*wi) * *d1;
            double c12i = 0.0;
            double c21i = 0.0;
            double c22i = -(*wi) * *d2;

            fb_dlaln2_solve_complex_2x2(c11, c11i, c12, c12i, c21, c21i, c22, c22i, b[0], b[ldb_val], b[1],
                                        b[1 + ldb_val], smini, info, &x1r, &x1i, &x2r, &x2i);

            x[0] = x1r;
            x[1] = x2r;
            x[ldx_val] = x1i;
            x[1 + ldx_val] = x2i;
            *xnorm = fmax(fb_dlaln2_abs1_complex(x1r, x1i), fb_dlaln2_abs1_complex(x2r, x2i));
            return;
        }
    }

    for (int j = 0; j < nw_val; j++) {
        for (int i = 0; i < na_val; i++) {
            x[i + j * ldx_val] = b[i + j * ldb_val];
            if (fabs(x[i + j * ldx_val]) > *xnorm) {
                *xnorm = fabs(x[i + j * ldx_val]);
            }
        }
    }
}
