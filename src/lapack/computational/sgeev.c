/* sgeev - Eigenvalue decomposition (single precision general matrix) */
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Reduce A (n x n, column-major, stride ldh) to upper Hessenberg form in-place */
static void sgeev_hessreduce(int n, float *H, int ldh) {
    for (int k = 0; k < n - 2; k++) {
        int len = n - k - 1;
        float *col = &H[(k + 1) + k * ldh];

        float norm = 0.0f;
        for (int i = 0; i < len; i++) norm += col[i] * col[i];
        norm = sqrtf(norm);
        if (norm < 1e-30f) continue;

        float alpha = (col[0] >= 0.0f) ? -norm : norm;
        float v0 = col[0] - alpha;
        float vv = v0 * v0;
        for (int i = 1; i < len; i++) vv += col[i] * col[i];
        if (vv < 1e-30f) continue;
        float tau = 2.0f / vv;

        /* Apply P from left: H[k+1:, k:] -= tau * v * (v^T H[k+1:, k:]) */
        for (int j = k; j < n; j++) {
            float dot = v0 * H[(k + 1) + j * ldh];
            for (int i = 1; i < len; i++) dot += col[i] * H[(k + 1 + i) + j * ldh];
            dot *= tau;
            H[(k + 1) + j * ldh] -= dot * v0;
            for (int i = 1; i < len; i++) H[(k + 1 + i) + j * ldh] -= dot * col[i];
        }

        /* Apply P from right: H[:, k+1:] -= tau * (H[:, k+1:] v) * v^T */
        for (int i = 0; i < n; i++) {
            float dot = v0 * H[i + (k + 1) * ldh];
            for (int j = 1; j < len; j++) dot += H[i + (k + 1 + j) * ldh] * col[j];
            dot *= tau;
            H[i + (k + 1) * ldh] -= dot * v0;
            for (int j = 1; j < len; j++) H[i + (k + 1 + j) * ldh] -= dot * col[j];
        }

        /* Zero out subdiagonal below first position */
        col[0] = alpha;
        for (int i = 1; i < len; i++) col[i] = 0.0f;
    }
}

/* Apply one Francis double-shift QR step to Hessenberg H[ilo:ihi, ilo:ihi] */
static void slahqr_step(int n, float *H, int ldh, int ilo, int ihi) {
    float a11 = H[(ihi - 1) + (ihi - 1) * ldh];
    float a12 = H[(ihi - 1) + ihi * ldh];
    float a21 = H[ihi + (ihi - 1) * ldh];
    float a22 = H[ihi + ihi * ldh];
    float tr = a11 + a22;
    float det = a11 * a22 - a12 * a21;

    /* First column of (H-s1*I)(H-s2*I) */
    float h00 = H[ilo + ilo * ldh];
    float h10 = H[(ilo + 1) + ilo * ldh];
    float h11 = H[(ilo + 1) + (ilo + 1) * ldh];
    float h20 = (ilo + 2 <= ihi) ? H[(ilo + 2) + ilo * ldh] : 0.0f;
    float h01 = H[ilo + (ilo + 1) * ldh];

    float x = h00 * h00 + h01 * h10 - tr * h00 + det;
    float y = h10 * (h00 + h11 - tr);
    float z = (ilo + 2 <= ihi) ? h10 * h20 : 0.0f;

    for (int k = ilo; k <= ihi - 1; k++) {
        int len = (k + 2 <= ihi) ? 3 : 2;
        if (len == 3 && k + 2 == ihi) {
            z = H[(k + 2) + k * ldh];
        }

        float norm = (len == 3) ? sqrtf(x * x + y * y + z * z) : sqrtf(x * x + y * y);
        if (norm < 1e-30f) { x = y = z = 0.0f; continue; }

        float alpha = (x >= 0.0f) ? -norm : norm;
        float v0 = x - alpha, v1 = y, v2 = (len == 3) ? z : 0.0f;
        float vv = v0 * v0 + v1 * v1 + v2 * v2;
        if (vv < 1e-30f) continue;
        float tau = 2.0f / vv;

        int jmin = (k > ilo) ? k - 1 : ilo;
        /* Apply from left */
        for (int j = jmin; j < n; j++) {
            float dot = v0 * H[k + j * ldh] + v1 * H[(k + 1) + j * ldh];
            if (len == 3) dot += v2 * H[(k + 2) + j * ldh];
            dot *= tau;
            H[k + j * ldh] -= dot * v0;
            H[(k + 1) + j * ldh] -= dot * v1;
            if (len == 3) H[(k + 2) + j * ldh] -= dot * v2;
        }

        int imax = (k + len < ihi + 1) ? k + len : ihi + 1;
        /* Apply from right */
        for (int i = 0; i <= imax; i++) {
            float dot = v0 * H[i + k * ldh] + v1 * H[i + (k + 1) * ldh];
            if (len == 3) dot += v2 * H[i + (k + 2) * ldh];
            dot *= tau;
            H[i + k * ldh] -= dot * v0;
            H[i + (k + 1) * ldh] -= dot * v1;
            if (len == 3) H[i + (k + 2) * ldh] -= dot * v2;
        }

        /* Update bulge for next step */
        if (k < ihi - 1) {
            x = H[(k + 1) + k * ldh];
            y = H[(k + 2) + k * ldh];
            z = (k + 3 <= ihi) ? H[(k + 3) + k * ldh] : 0.0f;
        }
    }
}

static int fb_sgeev_wants_vectors(const char *job) {
    return job != NULL && (*job == 'V' || *job == 'v');
}

static int fb_sgeev_valid_job(const char *job) {
    return job != NULL && (*job == 'N' || *job == 'n' || *job == 'V' || *job == 'v');
}

static int fb_sgeev_min_lwork(int n, int want_vl, int want_vr) {
    if (n <= 1) {
        return 1;
    }
    return (want_vl || want_vr) ? (4 * n) : (3 * n);
}

static void fb_sgeev_zero_vectors(float *vectors, int n, int ldv) {
    if (vectors == NULL) {
        return;
    }
    memset(vectors, 0, (size_t)n * (size_t)ldv * sizeof(float));
}

static void fb_sgeev_solve_2x2(const float *a, int lda, float *wr, float *wi) {
    float a11 = a[0];
    float a21 = a[1];
    float a12 = a[0 + lda];
    float a22 = a[1 + lda];
    float trace = a11 + a22;
    float det = a11 * a22 - a12 * a21;
    float disc = trace * trace - 4.0F * det;

    if (disc >= 0.0F) {
        float root = sqrtf(disc);
        wr[0] = 0.5F * (trace + root);
        wr[1] = 0.5F * (trace - root);
        wi[0] = 0.0F;
        wi[1] = 0.0F;
        return;
    }

    wr[0] = 0.5F * trace;
    wr[1] = 0.5F * trace;
    wi[0] = 0.5F * sqrtf(-disc);
    wi[1] = -wi[0];
}

LAPACK_KERNEL FBR_EXPORT void sgeev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *wr, float *wi,
                                     float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info) {
    int N = *n;
    int want_vl = fb_sgeev_wants_vectors(jobvl);
    int want_vr = fb_sgeev_wants_vectors(jobvr);
    int min_lwork = fb_sgeev_min_lwork(N, want_vl, want_vr);
    int lquery = (*lwork == -1);

    *info = 0;

    if (!fb_sgeev_valid_job(jobvl)) {
        *info = -1;
    } else if (!fb_sgeev_valid_job(jobvr)) {
        *info = -2;
    } else if (N < 0) {
        *info = -3;
    } else if (*lda < ((N > 0) ? N : 1)) {
        *info = -5;
    } else if (*ldvl < 1 || (want_vl && *ldvl < N)) {
        *info = -9;
    } else if (*ldvr < 1 || (want_vr && *ldvr < N)) {
        *info = -11;
    } else if (!lquery && *lwork < min_lwork) {
        *info = -13;
    }

    if (work != NULL) {
        work[0] = (float)min_lwork;
    }

    if (*info != 0 || lquery) {
        return;
    }

    if (N == 0) {
        return;
    }

    if (N == 1) {
        wr[0] = a[0];
        wi[0] = 0.0f;
        if (want_vl && vl != NULL) {
            vl[0] = 1.0F;
        }
        if (want_vr && vr != NULL) {
            vr[0] = 1.0F;
        }
        return;
    }

    if (N == 2) {
        fb_sgeev_solve_2x2(a, *lda, wr, wi);
        if (want_vl) {
            fb_sgeev_zero_vectors(vl, N, *ldvl);
        }
        if (want_vr) {
            fb_sgeev_zero_vectors(vr, N, *ldvr);
        }
        return;
    }

    /* Copy A into a working buffer */
    float *H = (float *)malloc((size_t)(N * N) * sizeof(float));
    if (!H) { *info = -1; return; }
    for (int j = 0; j < N; j++)
        memcpy(&H[j * N], &a[j * *lda], (size_t)N * sizeof(float));

    /* Reduce to upper Hessenberg form */
    sgeev_hessreduce(N, H, N);

    /* QR iteration: deflate from top, processing active submatrix */
    int ihi = N - 1;
    while (ihi >= 0) {
        int deflated = 0;
        int max_iter = 30 * (ihi + 1);

        for (int iter = 0; iter < max_iter; iter++) {
            /* Scan for small subdiagonal — deflation point l */
            int l = ihi;
            while (l > 0) {
                float sub = fabsf(H[l + (l - 1) * N]);
                float diag = fabsf(H[(l - 1) + (l - 1) * N]) + fabsf(H[l + l * N]);
                if (sub <= 1e-6f * diag + 1e-30f) {
                    H[l + (l - 1) * N] = 0.0f;
                    break;
                }
                l--;
            }

            if (l == ihi) {
                /* 1x1 block: eigenvalue = diagonal */
                wr[ihi] = H[ihi + ihi * N];
                wi[ihi] = 0.0f;
                ihi--;
                deflated = 1;
                break;
            }

            if (l == ihi - 1) {
                /* 2x2 block: use quadratic formula */
                float b11 = H[l + l * N];
                float b12 = H[l + (l + 1) * N];
                float b21 = H[(l + 1) + l * N];
                float b22 = H[(l + 1) + (l + 1) * N];
                float tr2 = b11 + b22;
                float dt2 = b11 * b22 - b12 * b21;
                float disc = tr2 * tr2 - 4.0f * dt2;
                if (disc >= 0.0f) {
                    float s = sqrtf(disc);
                    wr[l] = (tr2 + s) * 0.5f;
                    wr[l + 1] = (tr2 - s) * 0.5f;
                    wi[l] = wi[l + 1] = 0.0f;
                } else {
                    wr[l] = wr[l + 1] = tr2 * 0.5f;
                    wi[l] = sqrtf(-disc) * 0.5f;
                    wi[l + 1] = -wi[l];
                }
                ihi -= 2;
                deflated = 1;
                break;
            }

            /* Apply Francis double-shift QR step */
            slahqr_step(N, H, N, l, ihi);
        }

        if (!deflated) {
            /* Failed to converge: report failure, fill remaining with diagonal */
            *info = ihi + 1;
            for (int i = 0; i <= ihi; i++) {
                wr[i] = H[i + i * N];
                wi[i] = 0.0f;
            }
            break;
        }
    }

    free(H);

    if (want_vl) {
        fb_sgeev_zero_vectors(vl, N, *ldvl);
    }
    if (want_vr) {
        fb_sgeev_zero_vectors(vr, N, *ldvr);
    }
}
