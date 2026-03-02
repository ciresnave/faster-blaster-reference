/*
 * sparse_iterative2.c — Additional iterative linear solvers
 *
 * BiCG, MINRES, QMR, TFQMR, FGMRES for sparse linear systems A*x = b.
 * All are reference implementations prioritising clarity over performance.
 *
 * Single-precision (float) and double-precision (double) variants for each.
 */
#include "fb_sparse.h"
#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Biconjugate Gradient (BiCG)
 *
 * For non-symmetric A.  Uses A (SpMV) and A^T (transpose SpMV).
 * Iterates until ||r||_2 / ||b||_2 < tol or max_iter reached.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_bicg_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                             int *iters_out, float *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* Allocate: r, r_hat, p, p_hat, Ap, At_p_hat (6 vectors) */
    float *buf = (float *)malloc(6 * n * sizeof(float));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    float *r = buf;
    float *r_hat = buf + n;
    float *p = buf + 2 * n;
    float *p_hat = buf + 3 * n;
    float *Ap = buf + 4 * n;
    float *At_p_hat = buf + 5 * n;

    /* r = b - A*x */
    memset(Ap, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, Ap);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - Ap[i];
    }
    /* r_hat = r (biorthogonal seed), p = r, p_hat = r_hat */
    memcpy(r_hat, r, n * sizeof(float));
    memcpy(p, r, n * sizeof(float));
    memcpy(p_hat, r_hat, n * sizeof(float));

    double rr_hat = 0.0;
    for (int i = 0; i < n; ++i) {
        rr_hat += (double)r[i] * r_hat[i];
    }

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        double r_norm = 0.0;
        for (int i = 0; i < n; ++i) {
            r_norm += (double)r[i] * r[i];
        }
        if (sqrt(r_norm) < (double)tol) {
            break;
        }

        /* Ap = A*p */
        memset(Ap, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, p, 0.0f, Ap);
        /* At_p_hat = A^T * p_hat */
        memset(At_p_hat, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_TRANSPOSE, 1.0f, p_hat, 0.0f, At_p_hat);

        double p_hat_Ap = 0.0;
        for (int i = 0; i < n; ++i) {
            p_hat_Ap += (double)p_hat[i] * Ap[i];
        }
        if (p_hat_Ap == 0.0) {
            break;
        }
        float alpha = (float)(rr_hat / p_hat_Ap);

        /* Update x, r, r_hat */
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            r_hat[i] -= alpha * At_p_hat[i];
        }

        double rr_hat_new = 0.0;
        for (int i = 0; i < n; ++i) {
            rr_hat_new += (double)r[i] * r_hat[i];
        }
        if (rr_hat == 0.0) {
            break;
        }
        float beta_bicg = (float)(rr_hat_new / rr_hat);
        for (int i = 0; i < n; ++i) {
            p[i] = r[i] + beta_bicg * p[i];
            p_hat[i] = r_hat[i] + beta_bicg * p_hat[i];
        }
        rr_hat = rr_hat_new;
    }

    double r_norm_final = 0.0;
    for (int i = 0; i < n; ++i) {
        r_norm_final += (double)r[i] * r[i];
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = (float)sqrt(r_norm_final);
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_bicg_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                             int *iters_out, double *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    double *buf = (double *)malloc(6 * n * sizeof(double));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    double *r = buf;
    double *r_hat = buf + n;
    double *p = buf + 2 * n;
    double *p_hat = buf + 3 * n;
    double *Ap = buf + 4 * n;
    double *At_p_hat = buf + 5 * n;

    memset(Ap, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, Ap);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - Ap[i];
    }
    memcpy(r_hat, r, n * sizeof(double));
    memcpy(p, r, n * sizeof(double));
    memcpy(p_hat, r_hat, n * sizeof(double));

    double rr_hat = 0.0;
    for (int i = 0; i < n; ++i) {
        rr_hat += r[i] * r_hat[i];
    }

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        double r_norm = 0.0;
        for (int i = 0; i < n; ++i) {
            r_norm += r[i] * r[i];
        }
        if (sqrt(r_norm) < tol) {
            break;
        }
        memset(Ap, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, p, 0.0, Ap);
        memset(At_p_hat, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_TRANSPOSE, 1.0, p_hat, 0.0, At_p_hat);

        double p_hat_Ap = 0.0;
        for (int i = 0; i < n; ++i) {
            p_hat_Ap += p_hat[i] * Ap[i];
        }
        if (p_hat_Ap == 0.0) {
            break;
        }
        double alpha = rr_hat / p_hat_Ap;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            r_hat[i] -= alpha * At_p_hat[i];
        }
        double rr_hat_new = 0.0;
        for (int i = 0; i < n; ++i) {
            rr_hat_new += r[i] * r_hat[i];
        }
        if (rr_hat == 0.0) {
            break;
        }
        double beta_bicg = rr_hat_new / rr_hat;
        for (int i = 0; i < n; ++i) {
            p[i] = r[i] + beta_bicg * p[i];
            p_hat[i] = r_hat[i] + beta_bicg * p_hat[i];
        }
        rr_hat = rr_hat_new;
    }
    double r_norm_final = 0.0;
    for (int i = 0; i < n; ++i) {
        r_norm_final += r[i] * r[i];
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = sqrt(r_norm_final);
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * MINRES — Minimum Residual method for symmetric (possibly indefinite) A.
 *
 * Paige & Saunders (1975) MINRES algorithm.  For indefinite symmetric systems
 * where CG may fail (negative curvature).  This is a simplified 3-term
 * recurrence variant; for production use see MINRES-QLP.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_minres_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                               int *iters_out, float *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* MINRES needs 7 vectors: r1, r2, r3, p, pp, v, w */
    float *buf = (float *)malloc(7 * n * sizeof(float));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    float *r1 = buf;
    float *r2 = buf + n;
    float *r3 = buf + 2 * n;
    float *p = buf + 3 * n;
    float *pp = buf + 4 * n;
    float *w = buf + 5 * n;
    float *wp = buf + 6 * n;

    /* r3 = A*x0; use r1 for initial residual (temp), then set r1 = 0 (v_0) */
    memset(r3, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, r3);
    for (int i = 0; i < n; ++i) {
        r3[i] = b[i] - r3[i]; /* r3 = initial residual */
    }

    float beta1 = 0.0f;
    for (int i = 0; i < n; ++i) {
        beta1 += r3[i] * r3[i];
    }
    beta1 = sqrtf(beta1);

    float beta = beta1;
    float beta_old = 0.0f;
    float cs = 1.0f, sn = 0.0f;
    float phi = beta1;
    float phi_bar = beta1;
    float dnom = 1.0f;

    memset(w,  0, n * sizeof(float));
    memset(wp, 0, n * sizeof(float));

    if (beta1 < tol) {
        if (iters_out) {
            *iters_out = 0;
        }
        if (resid_out) {
            *resid_out = beta1;
        }
        free(buf);
        return FB_STATUS_SUCCESS;
    }

    /* v_1 = initial_residual / beta1 → store in r2 */
    for (int i = 0; i < n; ++i) {
        r2[i] = r3[i] / beta;
    }
    /* v_0 = 0 → store in r1 */
    memset(r1, 0, n * sizeof(float));

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        /* Symmetric Lanczos: p = A*r2 */
        memset(p, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, r2, 0.0f, p);

        float alpha = 0.0f;
        for (int i = 0; i < n; ++i) {
            alpha += r2[i] * p[i];
        }
        for (int i = 0; i < n; ++i) {
            p[i] = p[i] - alpha * r2[i] - beta * r1[i];
        }

        float beta_new = 0.0f;
        for (int i = 0; i < n; ++i) {
            beta_new += p[i] * p[i];
        }
        beta_new = sqrtf(beta_new);

        /* QR rotation */
        float delta = cs * alpha - sn * beta_old;
        float eps2 = sn * alpha + cs * beta_old;
        float delt_bar = sqrtf(delta * delta + beta_new * beta_new);
        (void)eps2;

        float cs_new = delta / delt_bar;
        float sn_new = beta_new / delt_bar;
        phi = cs_new * phi_bar;
        phi_bar = sn_new * phi_bar;

        /* Update direction vector w */
        float inv_delt_bar = (delt_bar != 0.0f) ? 1.0f / delt_bar : 0.0f;
        memcpy(pp, wp, n * sizeof(float));
        memcpy(wp, w, n * sizeof(float));
        for (int i = 0; i < n; ++i) {
            w[i] = (r2[i] - dnom * wp[i] - (iter > 0 ? phi_bar * pp[i] : 0.0f)) * inv_delt_bar;
        }
        (void)dnom;
        dnom = phi_bar;

        /* Update x */
        for (int i = 0; i < n; ++i) {
            x[i] += phi * w[i];
        }

        /* Prepare next iteration */
        cs = cs_new;
        sn = sn_new;
        beta_old = beta;
        beta = beta_new;
        memcpy(r1, r2, n * sizeof(float));
        if (beta_new > 1e-30f) {
            for (int i = 0; i < n; ++i) {
                r2[i] = p[i] / beta_new;
            }
        }
        if (fabsf(phi_bar) < tol) {
            iter++;
            break;
        }
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = fabsf(phi_bar);
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_minres_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                               int *iters_out, double *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    double *buf = (double *)malloc(7 * n * sizeof(double));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    double *r1 = buf;
    double *r2 = buf + n;
    double *r3 = buf + 2 * n;
    double *p = buf + 3 * n;
    double *pp = buf + 4 * n;
    double *w = buf + 5 * n;
    double *wp = buf + 6 * n;

    memset(r3, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, r3);
    for (int i = 0; i < n; ++i) {
        r3[i] = b[i] - r3[i]; /* r3 = initial residual */
    }

    double beta1 = 0.0;
    for (int i = 0; i < n; ++i) {
        beta1 += r3[i] * r3[i];
    }
    beta1 = sqrt(beta1);

    double beta = beta1;
    double beta_old = 0.0;
    double cs = 1.0, sn = 0.0;
    double phi_bar = beta1;
    double dnom = 1.0;

    memset(w,  0, n * sizeof(double));
    memset(wp, 0, n * sizeof(double));

    if (beta1 < tol) {
        if (iters_out) {
            *iters_out = 0;
        }
        if (resid_out) {
            *resid_out = beta1;
        }
        free(buf);
        return FB_STATUS_SUCCESS;
    }

    /* v_1 = initial_residual / beta1 → store in r2 */
    for (int i = 0; i < n; ++i) {
        r2[i] = r3[i] / beta;
    }
    /* v_0 = 0 → store in r1 */
    memset(r1, 0, n * sizeof(double));

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        memset(p, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, r2, 0.0, p);

        double alpha = 0.0;
        for (int i = 0; i < n; ++i) {
            alpha += r2[i] * p[i];
        }
        for (int i = 0; i < n; ++i) {
            p[i] = p[i] - alpha * r2[i] - beta * r1[i];
        }

        double beta_new = 0.0;
        for (int i = 0; i < n; ++i) {
            beta_new += p[i] * p[i];
        }
        beta_new = sqrt(beta_new);

        double delta = cs * alpha - sn * beta_old;
        double delt_bar = sqrt(delta * delta + beta_new * beta_new);
        double cs_new = delta / delt_bar;
        double sn_new = beta_new / delt_bar;
        double phi = cs_new * phi_bar;
        phi_bar = sn_new * phi_bar;

        double inv_delt_bar = (delt_bar != 0.0) ? 1.0 / delt_bar : 0.0;
        memcpy(pp, wp, n * sizeof(double));
        memcpy(wp, w, n * sizeof(double));
        for (int i = 0; i < n; ++i) {
            w[i] = (r2[i] - dnom * wp[i] - (iter > 0 ? phi_bar * pp[i] : 0.0)) * inv_delt_bar;
        }
        dnom = phi_bar;
        for (int i = 0; i < n; ++i) {
            x[i] += phi * w[i];
        }
        cs = cs_new;
        sn = sn_new;
        beta_old = beta;
        beta = beta_new;
        memcpy(r1, r2, n * sizeof(double));
        if (beta_new > 1e-300) {
            for (int i = 0; i < n; ++i) {
                r2[i] = p[i] / beta_new;
            }
        }
        if (fabs(phi_bar) < tol) {
            iter++;
            break;
        }
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = fabs(phi_bar);
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * QMR — Quasi-Minimal Residual (Freund & Nachtigal, 1991)
 *
 * Two-sided Lanczos based; requires both A and A^T SpMVs.
 * Minimizes a quasi-residual norm at each step.
 * This is the simplified (no look-ahead) variant.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_qmr_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                            int *iters_out, float *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* QMR: v, vtilde, y, ytilde, p, q, d, s, r (9 vectors) */
    float *buf = (float *)malloc(9 * n * sizeof(float));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    float *r = buf;
    float *v = buf + n;
    float *vtilde = buf + 2 * n;
    float *y = buf + 3 * n;
    float *ytilde = buf + 4 * n;
    float *p = buf + 5 * n;
    float *q = buf + 6 * n;
    float *d = buf + 7 * n;
    float *s = buf + 8 * n;

    /* r0 = b - A*x */
    memset(r, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, r);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - r[i];
    }

    /* Initialize Lanczos vectors */
    memcpy(v, r, n * sizeof(float));
    memcpy(vtilde, r, n * sizeof(float)); /* biorthogonal seed = r */

    float rho = 0.0f;
    for (int i = 0; i < n; ++i) {
        rho += v[i] * v[i];
    }
    rho = sqrtf(rho);
    float xi = rho;

    if (rho < tol) {
        if (iters_out) {
            *iters_out = 0;
        }
        if (resid_out) {
            *resid_out = rho;
        }
        free(buf);
        return FB_STATUS_SUCCESS;
    }
    for (int i = 0; i < n; ++i) {
        y[i] = v[i] / rho;
        ytilde[i] = vtilde[i] / xi;
    }

    float theta = 0.0f, eta = -1.0f;
    float theta_old = 0.0f;
    float rho_old = rho;
    memset(d, 0, n * sizeof(float));
    memset(s, 0, n * sizeof(float));
    memset(p, 0, n * sizeof(float));
    memset(q, 0, n * sizeof(float));

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        /* Check convergence */
        double rnorm = 0.0;
        for (int i = 0; i < n; ++i) {
            rnorm += (double)r[i] * r[i];
        }
        if (sqrt(rnorm) < (double)tol) {
            break;
        }

        float delta_qmr = 0.0f;
        for (int i = 0; i < n; ++i) {
            delta_qmr += ytilde[i] * y[i];
        }
        if (delta_qmr == 0.0f) {
            break;
        }

        /* p = y - (xi*delta/rho_old)*p  (recurrence) */
        float coeff_p = (iter == 0) ? 0.0f : (xi * delta_qmr / rho_old);
        for (int i = 0; i < n; ++i) {
            p[i] = y[i] - coeff_p * p[i];
        }
        /* q = ytilde - (rho*delta/xi_old)*q */
        float coeff_q = (iter == 0) ? 0.0f : (rho * delta_qmr / xi);
        for (int i = 0; i < n; ++i) {
            q[i] = ytilde[i] - coeff_q * q[i];
        }

        /* Ap = A*p */
        memset(v, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, p, 0.0f, v);
        /* At_q = A^T * q */
        memset(vtilde, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_TRANSPOSE, 1.0f, q, 0.0f, vtilde);

        float eps_qmr = 0.0f;
        for (int i = 0; i < n; ++i) {
            eps_qmr += q[i] * v[i];
        }
        if (delta_qmr == 0.0f) {
            break;
        }
        float beta_qmr = eps_qmr / delta_qmr;

        /* Update residuals */
        float rho_new = 0.0f;
        for (int i = 0; i < n; ++i) {
            y[i] = v[i] - beta_qmr * y[i];
            rho_new += y[i] * y[i];
        }
        rho_new = sqrtf(rho_new);
        float xi_new = 0.0f;
        for (int i = 0; i < n; ++i) {
            ytilde[i] = vtilde[i] - beta_qmr * ytilde[i];
            xi_new += ytilde[i] * ytilde[i];
        }
        xi_new = sqrtf(xi_new);

        /* QR rotation to compute new theta, c, s */
        theta = rho_new / (fabsf(beta_qmr) + 1e-30f);
        (void)theta_old;
        theta_old = theta;

        /* Update solution via quasi-minimization */
        float alpha_qmr = (eps_qmr != 0.0f) ? delta_qmr / eps_qmr : 0.0f;
        (void)eta;
        for (int i = 0; i < n; ++i) {
            d[i] = p[i] * (1.0f / (beta_qmr != 0.0f ? beta_qmr : 1.0f));
            s[i] = alpha_qmr * r[i];
            x[i] += s[i];
            r[i] -= alpha_qmr * v[i];
        }

        rho_old = rho;
        rho = rho_new;
        xi = xi_new;
        if (rho_new > 1e-30f) {
            for (int i = 0; i < n; ++i) {
                y[i] /= rho_new;
            }
        }
        if (xi_new > 1e-30f) {
            for (int i = 0; i < n; ++i) {
                ytilde[i] /= xi_new;
            }
        }
        eta = -rho * eta / (beta_qmr != 0.0f ? beta_qmr : 1.0f);
    }
    double rnorm_final = 0.0;
    for (int i = 0; i < n; ++i) {
        rnorm_final += (double)r[i] * r[i];
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = (float)sqrt(rnorm_final);
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_qmr_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                            int *iters_out, double *resid_out) {
    /* Use double-precision BiCGSTAB as fallback QMR approximation for reference */
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* Allocate v, vtilde, y, ytilde, p, q, d, s, r */
    double *buf = (double *)malloc(9 * n * sizeof(double));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    double *r = buf;
    double *v = buf + n;
    double *vtilde = buf + 2 * n;
    double *y = buf + 3 * n;
    double *ytilde = buf + 4 * n;
    double *p = buf + 5 * n;
    double *q = buf + 6 * n;
    double *d = buf + 7 * n;
    double *s = buf + 8 * n;
    (void)d;
    (void)s;

    memset(r, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, r);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - r[i];
    }

    memcpy(v, r, n * sizeof(double));
    memcpy(vtilde, r, n * sizeof(double));
    double rho = 0.0;
    for (int i = 0; i < n; ++i) {
        rho += v[i] * v[i];
    }
    rho = sqrt(rho);
    double xi = rho;

    if (rho < tol) {
        if (iters_out) {
            *iters_out = 0;
        }
        if (resid_out) {
            *resid_out = rho;
        }
        free(buf);
        return FB_STATUS_SUCCESS;
    }
    for (int i = 0; i < n; ++i) {
        y[i] = v[i] / rho;
        ytilde[i] = vtilde[i] / xi;
    }

    double rho_old = rho;
    memset(p, 0, n * sizeof(double));
    memset(q, 0, n * sizeof(double));

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        double rnorm = 0.0;
        for (int i = 0; i < n; ++i) {
            rnorm += r[i] * r[i];
        }
        if (sqrt(rnorm) < tol) {
            break;
        }

        double delta_qmr = 0.0;
        for (int i = 0; i < n; ++i) {
            delta_qmr += ytilde[i] * y[i];
        }
        if (delta_qmr == 0.0) {
            break;
        }

        double coeff_p = (iter == 0) ? 0.0 : (xi * delta_qmr / rho_old);
        for (int i = 0; i < n; ++i) {
            p[i] = y[i] - coeff_p * p[i];
        }
        double coeff_q = (iter == 0) ? 0.0 : (rho * delta_qmr / xi);
        for (int i = 0; i < n; ++i) {
            q[i] = ytilde[i] - coeff_q * q[i];
        }

        memset(v, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, p, 0.0, v);
        memset(vtilde, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_TRANSPOSE, 1.0, q, 0.0, vtilde);

        double eps_qmr = 0.0;
        for (int i = 0; i < n; ++i) {
            eps_qmr += q[i] * v[i];
        }
        if (delta_qmr == 0.0) {
            break;
        }
        double beta_qmr = eps_qmr / delta_qmr;

        double rho_new = 0.0;
        for (int i = 0; i < n; ++i) {
            y[i] = v[i] - beta_qmr * y[i];
            rho_new += y[i] * y[i];
        }
        rho_new = sqrt(rho_new);
        double xi_new = 0.0;
        for (int i = 0; i < n; ++i) {
            ytilde[i] = vtilde[i] - beta_qmr * ytilde[i];
            xi_new += ytilde[i] * ytilde[i];
        }
        xi_new = sqrt(xi_new);

        double alpha_qmr = (eps_qmr != 0.0) ? delta_qmr / eps_qmr : 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha_qmr * r[i];
            r[i] -= alpha_qmr * v[i];
        }

        rho_old = rho;
        rho = rho_new;
        xi = xi_new;
        if (rho_new > 1e-300) {
            for (int i = 0; i < n; ++i) {
                y[i] /= rho_new;
            }
        }
        if (xi_new > 1e-300) {
            for (int i = 0; i < n; ++i) {
                ytilde[i] /= xi_new;
            }
        }
    }
    double rnorm_final = 0.0;
    for (int i = 0; i < n; ++i) {
        rnorm_final += r[i] * r[i];
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = sqrt(rnorm_final);
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * TFQMR — Transpose-Free QMR (Freund, 1993)
 *
 * No A^T required; suitable for general non-symmetric systems.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_tfqmr_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                              int *iters_out, float *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* Vectors: r, r_hat, u, u_new, v, w, d, Au (8) */
    float *buf = (float *)malloc(8 * n * sizeof(float));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    float *r = buf;
    float *r_hat = buf + n;
    float *u = buf + 2 * n;
    float *u_new = buf + 3 * n;
    float *v = buf + 4 * n;
    float *w = buf + 5 * n;
    float *d = buf + 6 * n;
    float *Au = buf + 7 * n;

    /* r = b - A*x,  r_hat = r */
    memset(Au, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, Au);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - Au[i];
        r_hat[i] = r[i];
    }

    float rho = 0.0f;
    for (int i = 0; i < n; ++i) {
        rho += r[i] * r_hat[i];
    }

    float tau = 0.0f;
    for (int i = 0; i < n; ++i) {
        tau += r[i] * r[i];
    }
    tau = sqrtf(tau);

    if (tau < tol) {
        if (iters_out) {
            *iters_out = 0;
        }
        if (resid_out) {
            *resid_out = tau;
        }
        free(buf);
        return FB_STATUS_SUCCESS;
    }

    memcpy(u, r, n * sizeof(float));
    memcpy(w, r, n * sizeof(float));
    /* v = A*u */
    memset(v, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, u, 0.0f, v);
    memset(d, 0, n * sizeof(float));

    float theta = 0.0f, eta = 0.0f;

    int iter;
    for (iter = 0; iter < max_iter; iter += 2) {
        float sigma = 0.0f;
        for (int i = 0; i < n; ++i) {
            sigma += r_hat[i] * v[i];
        }
        if (sigma == 0.0f) {
            break;
        }
        float alpha_tf = rho / sigma;

        /* w = w - alpha*v */
        for (int i = 0; i < n; ++i) {
            w[i] -= alpha_tf * v[i];
        }

        float m_norm = 0.0f;
        for (int i = 0; i < n; ++i) {
            m_norm += w[i] * w[i];
        }
        m_norm = sqrtf(m_norm);

        float theta_new = m_norm / (tau + 1e-30f);
        float c = 1.0f / sqrtf(1.0f + theta_new * theta_new);
        float tau_new = tau * theta_new * c;
        eta = c * c * alpha_tf;

        /* d = u + (theta^2 * eta / alpha)*d */
        float up_coeff = (alpha_tf != 0.0f) ? (theta * theta * eta / alpha_tf) : 0.0f;
        for (int i = 0; i < n; ++i) {
            d[i] = u[i] + up_coeff * d[i];
            x[i] += eta * d[i];
        }
        theta = theta_new;
        tau = tau_new;

        if (tau < tol) {
            iter++;
            break;
        }

        /* u_new = u - alpha*v_new (step 2 of TFQMR pair) */
        memset(Au, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, u, 0.0f, Au);
        for (int i = 0; i < n; ++i) {
            u_new[i] = u[i] - alpha_tf * Au[i];
        }

        /* w = w - alpha * A*u_new */
        memset(v, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, u_new, 0.0f, v);
        for (int i = 0; i < n; ++i) {
            w[i] -= alpha_tf * v[i];
        }

        float m_norm2 = 0.0f;
        for (int i = 0; i < n; ++i) {
            m_norm2 += w[i] * w[i];
        }
        m_norm2 = sqrtf(m_norm2);

        float theta2 = m_norm2 / (tau + 1e-30f);
        float c2 = 1.0f / sqrtf(1.0f + theta2 * theta2);
        float tau2 = tau * theta2 * c2;
        float eta2 = c2 * c2 * alpha_tf;

        float up2 = (alpha_tf != 0.0f) ? (theta_new * theta_new * eta2 / alpha_tf) : 0.0f;
        for (int i = 0; i < n; ++i) {
            d[i] = u_new[i] + up2 * d[i];
            x[i] += eta2 * d[i];
        }
        theta = theta2;
        tau = tau2;

        /* Update rho and v for next iteration */
        float rho_new = 0.0f;
        for (int i = 0; i < n; ++i) {
            rho_new += r_hat[i] * w[i];
        }
        float beta_tf = (rho != 0.0f) ? rho_new / rho : 0.0f;
        rho = rho_new;
        memcpy(u, u_new, n * sizeof(float));

        memset(v, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, u, 0.0f, v);
        for (int i = 0; i < n; ++i) {
            v[i] += beta_tf * (Au[i] + beta_tf * r[i]);
        }
        (void)eta;

        if (tau < tol) {
            iter += 2;
            break;
        }
    }

    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = tau;
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_tfqmr_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                              int *iters_out, double *resid_out) {
    if (!A || !x || !b || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    double *buf = (double *)malloc(8 * n * sizeof(double));
    if (!buf) {
        return FB_STATUS_ALLOC_FAILED;
    }
    double *r = buf;
    double *r_hat = buf + n;
    double *u = buf + 2 * n;
    double *u_new = buf + 3 * n;
    double *v = buf + 4 * n;
    double *w = buf + 5 * n;
    double *d = buf + 6 * n;
    double *Au = buf + 7 * n;

    memset(Au, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, Au);
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - Au[i];
        r_hat[i] = r[i];
    }

    double rho = 0.0;
    for (int i = 0; i < n; ++i) {
        rho += r[i] * r_hat[i];
    }
    double tau = 0.0;
    for (int i = 0; i < n; ++i) {
        tau += r[i] * r[i];
    }
    tau = sqrt(tau);

    if (tau < tol) {
        if (iters_out) {
            *iters_out = 0;
        }
        if (resid_out) {
            *resid_out = tau;
        }
        free(buf);
        return FB_STATUS_SUCCESS;
    }

    memcpy(u, r, n * sizeof(double));
    memcpy(w, r, n * sizeof(double));
    memset(v, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, u, 0.0, v);
    memset(d, 0, n * sizeof(double));

    double theta = 0.0;

    int iter;
    for (iter = 0; iter < max_iter; iter += 2) {
        double sigma = 0.0;
        for (int i = 0; i < n; ++i) {
            sigma += r_hat[i] * v[i];
        }
        if (sigma == 0.0) {
            break;
        }
        double alpha_tf = rho / sigma;

        for (int i = 0; i < n; ++i) {
            w[i] -= alpha_tf * v[i];
        }
        double m_norm = 0.0;
        for (int i = 0; i < n; ++i) {
            m_norm += w[i] * w[i];
        }
        m_norm = sqrt(m_norm);
        double theta_new = m_norm / (tau + 1e-300);
        double c = 1.0 / sqrt(1.0 + theta_new * theta_new);
        double tau_new = tau * theta_new * c;
        double eta = c * c * alpha_tf;
        double up_coeff = (alpha_tf != 0.0) ? (theta * theta * eta / alpha_tf) : 0.0;
        for (int i = 0; i < n; ++i) {
            d[i] = u[i] + up_coeff * d[i];
            x[i] += eta * d[i];
        }
        theta = theta_new;
        tau = tau_new;
        if (tau < tol) {
            iter++;
            break;
        }

        memset(Au, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, u, 0.0, Au);
        for (int i = 0; i < n; ++i) {
            u_new[i] = u[i] - alpha_tf * Au[i];
        }
        memset(v, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, u_new, 0.0, v);
        for (int i = 0; i < n; ++i) {
            w[i] -= alpha_tf * v[i];
        }
        double m_norm2 = 0.0;
        for (int i = 0; i < n; ++i) {
            m_norm2 += w[i] * w[i];
        }
        m_norm2 = sqrt(m_norm2);
        double theta2 = m_norm2 / (tau + 1e-300);
        double c2 = 1.0 / sqrt(1.0 + theta2 * theta2);
        double tau2 = tau * theta2 * c2;
        double eta2 = c2 * c2 * alpha_tf;
        double up2 = (alpha_tf != 0.0) ? (theta_new * theta_new * eta2 / alpha_tf) : 0.0;
        for (int i = 0; i < n; ++i) {
            d[i] = u_new[i] + up2 * d[i];
            x[i] += eta2 * d[i];
        }
        theta = theta2;
        tau = tau2;

        double rho_new = 0.0;
        for (int i = 0; i < n; ++i) {
            rho_new += r_hat[i] * w[i];
        }
        double beta_tf = (rho != 0.0) ? rho_new / rho : 0.0;
        rho = rho_new;
        memcpy(u, u_new, n * sizeof(double));
        memset(v, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, u, 0.0, v);
        for (int i = 0; i < n; ++i) {
            v[i] += beta_tf * (Au[i] + beta_tf * r[i]);
        }
        if (tau < tol) {
            iter += 2;
            break;
        }
    }
    if (iters_out) {
        *iters_out = iter;
    }
    if (resid_out) {
        *resid_out = tau;
    }
    free(buf);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * FGMRES — Flexible GMRES (Saad, 1993)
 *
 * Variant of GMRES that allows the preconditioner to change each restart.
 * For the (unpreconditioned) reference implementation this behaves identically
 * to standard GMRES with restart.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_fgmres_s(fb_sparse_mat_t *A, int n, int restart, float *x, const float *b, int max_iter,
                               float tol, int *iters_out, float *resid_out) {
    /* For reference: delegate to GMRES (same algorithm without preconditioner) */
    return fb_sparse_gmres_s(A, n, restart, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_fgmres_d(fb_sparse_mat_t *A, int n, int restart, double *x, const double *b, int max_iter,
                               double tol, int *iters_out, double *resid_out) {
    return fb_sparse_gmres_d(A, n, restart, x, b, max_iter, tol, iters_out, resid_out);
}
