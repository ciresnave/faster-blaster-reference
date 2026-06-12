#include <blas_reference.h>

static inline float _Complex cung2l_canonicalize(float _Complex value) {
    float real_part = crealf(value);
    float imag_part = cimagf(value);

    if (real_part == 0.0F) {
        real_part = 0.0F;
    }
    if (imag_part == 0.0F) {
        imag_part = 0.0F;
    }

    return real_part + (imag_part * _Complex_I);
}

/* CUNG2L - Generate m-by-n unitary matrix Q from QL factorization (unblocked).
 * Complex single precision. Q = H(1)*H(2)*...*H(k) where H(i) = I - tau*v*v^H. */
LAPACK_KERNEL FBR_EXPORT void cung2l_(int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *info) {
    int m_local;
    int n_local;
    int k_local;
    int lda_local;

    if (!m || !n || !k || !info) {
        return;
    }

    m_local = *m;
    n_local = *n;
    k_local = *k;
    lda_local = *lda;
    *info = 0;
    if (m_local < 0) {
        *info = -1;
        return;
    }
    if (n_local < 0 || n_local > m_local) {
        *info = -2;
        return;
    }
    if (k_local < 0 || k_local > n_local) {
        *info = -3;
        return;
    }
    if (lda_local < (m_local > 1 ? m_local : 1)) {
        *info = -5;
        return;
    }
    if (n_local == 0) {
        return;
    }

    for (int j = 0; j < n_local - k_local; ++j) {
        for (int i = 0; i < m_local; ++i) {
            a[i + (j * lda_local)] = cung2l_canonicalize(0.0F);
        }
        a[(m_local - n_local + j) + (j * lda_local)] = cung2l_canonicalize(1.0F);
    }

    for (int idx = 0; idx < k_local; ++idx) {
        int ii = n_local - k_local + idx;
        int rows = m_local - k_local + idx + 1;

        a[(rows - 1) + (ii * lda_local)] = cung2l_canonicalize(1.0F);
        if (ii > 0) {
            for (int j = 0; j < ii; ++j) {
                float _Complex dot = 0.0F;

                for (int l = 0; l < rows; ++l) {
                    dot += conjf(a[l + (ii * lda_local)]) * a[l + (j * lda_local)];
                }
                work[j] = dot;
            }
            for (int j = 0; j < ii; ++j) {
                float _Complex t = tau[idx] * work[j];

                for (int l = 0; l < rows; ++l) {
                    a[l + (j * lda_local)] =
                        cung2l_canonicalize(a[l + (j * lda_local)] - (t * a[l + (ii * lda_local)]));
                }
            }
        }
        for (int l = 0; l < rows - 1; ++l) {
            a[l + (ii * lda_local)] = cung2l_canonicalize(a[l + (ii * lda_local)] * (-tau[idx]));
        }
        a[(rows - 1) + (ii * lda_local)] = cung2l_canonicalize(1.0F - tau[idx]);
        for (int l = rows; l < m_local; ++l) {
            a[l + (ii * lda_local)] = cung2l_canonicalize(0.0F);
        }
    }
}
