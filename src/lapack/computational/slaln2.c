/* slaln2 - Solve 2×2 linear system */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

static void fb_slaln2_divide(float br, float bi, float cr, float ci, float *xr, float *xi) {
    float denom = (cr * cr) + (ci * ci);

    *xr = ((br * cr) + (bi * ci)) / denom;
    *xi = ((bi * cr) - (br * ci)) / denom;
}

static float fb_slaln2_abs1_complex(float real_part, float imag_part) {
    return fabsf(real_part) + fabsf(imag_part);
}

static void fb_slaln2_multiply_complex(float ar, float ai, float br, float bi, float *cr, float *ci) {
    *cr = (ar * br) - (ai * bi);
    *ci = (ar * bi) + (ai * br);
}

static void fb_slaln2_swap_float(float *left, float *right) {
    float tmp = *left;

    *left = *right;
    *right = tmp;
}

static void fb_slaln2_perturb_real(float *pivot, float smini) {
    if (fabsf(*pivot) >= smini) {
        return;
    }

    *pivot = copysignf(smini, (*pivot == 0.0F) ? 1.0F : *pivot);
}

static void fb_slaln2_perturb_complex(float *real_part, float *imag_part, float smini) {
    float magnitude = fb_slaln2_abs1_complex(*real_part, *imag_part);

    if (magnitude >= smini) {
        return;
    }

    if (magnitude == 0.0F) {
        *real_part = smini;
        *imag_part = 0.0F;
        return;
    }

    *real_part *= smini / magnitude;
    *imag_part *= smini / magnitude;
}

static void fb_slaln2_solve_real_2x2(float c11, float c12, float c21, float c22, float b1, float b2, float smini,
                                     int *info, float *x1, float *x2) {
    if (fabsf(c21) > fabsf(c11)) {
        fb_slaln2_swap_float(&c11, &c21);
        fb_slaln2_swap_float(&c12, &c22);
        fb_slaln2_swap_float(&b1, &b2);
    }

    if (fabsf(c11) < smini) {
        fb_slaln2_perturb_real(&c11, smini);
        *info = 1;
    }

    {
        float factor = c21 / c11;

        c22 -= factor * c12;
        b2 -= factor * b1;
    }

    if (fabsf(c22) < smini) {
        fb_slaln2_perturb_real(&c22, smini);
        *info = 1;
    }

    *x2 = b2 / c22;
    *x1 = (b1 - (c12 * *x2)) / c11;
}

static void fb_slaln2_solve_complex_2x2(float c11r, float c11i, float c12r, float c12i, float c21r, float c21i,
                                        float c22r, float c22i, float b1r, float b1i, float b2r, float b2i, float smini,
                                        int *info, float *x1r, float *x1i, float *x2r, float *x2i) {
    if (fb_slaln2_abs1_complex(c21r, c21i) > fb_slaln2_abs1_complex(c11r, c11i)) {
        fb_slaln2_swap_float(&c11r, &c21r);
        fb_slaln2_swap_float(&c11i, &c21i);
        fb_slaln2_swap_float(&c12r, &c22r);
        fb_slaln2_swap_float(&c12i, &c22i);
        fb_slaln2_swap_float(&b1r, &b2r);
        fb_slaln2_swap_float(&b1i, &b2i);
    }

    if (fb_slaln2_abs1_complex(c11r, c11i) < smini) {
        fb_slaln2_perturb_complex(&c11r, &c11i, smini);
        *info = 1;
    }

    {
        float factorr;
        float factori;
        float workr;
        float worki;

        fb_slaln2_divide(c21r, c21i, c11r, c11i, &factorr, &factori);
        fb_slaln2_multiply_complex(factorr, factori, c12r, c12i, &workr, &worki);
        c22r -= workr;
        c22i -= worki;

        fb_slaln2_multiply_complex(factorr, factori, b1r, b1i, &workr, &worki);
        b2r -= workr;
        b2i -= worki;
    }

    if (fb_slaln2_abs1_complex(c22r, c22i) < smini) {
        fb_slaln2_perturb_complex(&c22r, &c22i, smini);
        *info = 1;
    }

    fb_slaln2_divide(b2r, b2i, c22r, c22i, x2r, x2i);

    {
        float workr;
        float worki;

        fb_slaln2_multiply_complex(c12r, c12i, *x2r, *x2i, &workr, &worki);
        b1r -= workr;
        b1i -= worki;
    }

    fb_slaln2_divide(b1r, b1i, c11r, c11i, x1r, x1i);
}

LAPACK_KERNEL FBR_EXPORT void slaln2_(int *ltrans, int *na, int *nw, float *smin, float *ca, float *a, int *lda,
                                      float *d1, float *d2, float *b, int *ldb, float *wr, float *wi, float *x,
                                      int *ldx, float *scale, float *xnorm, int *info) {
    int na_val = *na, nw_val = *nw, lda_val = *lda, ldb_val = *ldb, ldx_val = *ldx;
    float safe_min = 2.0f * FLT_MIN;
    float smini = (*smin > safe_min) ? *smin : safe_min;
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

    *scale = 1.0f;
    *xnorm = 0.0f;
    *info = 0;

    if (na_val == 1) {
        if (nw_val == 1) {
            float csr = (*ca * a[0]) - (*wr * *d1);
            float cnorm = fabsf(csr);
            float bnorm;

            if (cnorm < smini) {
                csr = smini;
                cnorm = smini;
                *info = 1;
            }

            bnorm = fabsf(b[0]);
            if (cnorm < 1.0f && bnorm > 1.0f && bnorm > (1.0f / safe_min) * cnorm) {
                *scale = 1.0f / bnorm;
            }

            x[0] = (b[0] * *scale) / csr;
            *xnorm = fabsf(x[0]);
            return;
        }

        if (nw_val == 2) {
            float csr = (*ca * a[0]) - (*wr * *d1);
            float csi = -(*wi) * *d1;
            float cnorm = fabsf(csr) + fabsf(csi);
            float bnorm = fabsf(b[0]) + fabsf(b[ldb_val]);

            if (cnorm < smini) {
                csr = smini;
                csi = 0.0f;
                cnorm = smini;
                *info = 1;
            }

            if (cnorm < 1.0f && bnorm > 1.0f && bnorm > (1.0f / safe_min) * cnorm) {
                *scale = 1.0f / bnorm;
            }

            fb_slaln2_divide(b[0] * *scale, b[ldb_val] * *scale, csr, csi, &x[0], &x[ldx_val]);
            *xnorm = fabsf(x[0]) + fabsf(x[ldx_val]);
            return;
        }
    }

    if (na_val == 2) {
        float a11 = a[0];
        float a21 = a[1];
        float a12 = a[lda_val];
        float a22 = a[lda_val + 1];
        float c11 = (*ca * a11) - (*wr * *d1);
        float c12 = *ca * (transpose ? a21 : a12);
        float c21 = *ca * (transpose ? a12 : a21);
        float c22 = (*ca * a22) - (*wr * *d2);

        if (nw_val == 1) {
            fb_slaln2_solve_real_2x2(c11, c12, c21, c22, b[0], b[1], smini, info, &x[0], &x[1]);
            *xnorm = fmaxf(fabsf(x[0]), fabsf(x[1]));
            return;
        }

        {
            float x1r;
            float x1i;
            float x2r;
            float x2i;
            float c11i = -(*wi) * *d1;
            float c12i = 0.0F;
            float c21i = 0.0F;
            float c22i = -(*wi) * *d2;

            fb_slaln2_solve_complex_2x2(c11, c11i, c12, c12i, c21, c21i, c22, c22i, b[0], b[ldb_val], b[1],
                                        b[1 + ldb_val], smini, info, &x1r, &x1i, &x2r, &x2i);

            x[0] = x1r;
            x[1] = x2r;
            x[ldx_val] = x1i;
            x[1 + ldx_val] = x2i;
            *xnorm = fmaxf(fb_slaln2_abs1_complex(x1r, x1i), fb_slaln2_abs1_complex(x2r, x2i));
            return;
        }
    }

    for (int j = 0; j < nw_val; j++) {
        for (int i = 0; i < na_val; i++) {
            x[i + j * ldx_val] = b[i + j * ldb_val];
            if (fabsf(x[i + j * ldx_val]) > *xnorm) {
                *xnorm = fabsf(x[i + j * ldx_val]);
            }
        }
    }
}
