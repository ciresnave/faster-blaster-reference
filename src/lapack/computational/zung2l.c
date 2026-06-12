#include <blas_reference.h>

static inline double _Complex zung2l_canonicalize(double _Complex value) {
    double real_part = creal(value);
    double imag_part = cimag(value);

    if (real_part == 0.0) {
        real_part = 0.0;
    }
    if (imag_part == 0.0) {
        imag_part = 0.0;
    }

    return real_part + (imag_part * _Complex_I);
}

/* ZUNG2L - Generate m-by-n unitary matrix Q from QL factorization (unblocked).
 * Complex double precision. Q = H(1)*H(2)*...*H(k) where H(i) = I - tau*v*v^H. */
LAPACK_KERNEL FBR_EXPORT void zung2l_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *info) {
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
            a[i + (j * lda_local)] = zung2l_canonicalize(0.0);
        }
        a[(m_local - n_local + j) + (j * lda_local)] = zung2l_canonicalize(1.0);
    }

    for (int idx = 0; idx < k_local; ++idx) {
        int ii = n_local - k_local + idx;
        int rows = m_local - k_local + idx + 1;

        a[(rows - 1) + (ii * lda_local)] = zung2l_canonicalize(1.0);
        if (ii > 0) {
            for (int j = 0; j < ii; ++j) {
                double _Complex dot = 0.0;

                for (int l = 0; l < rows; ++l) {
                    dot += conj(a[l + (ii * lda_local)]) * a[l + (j * lda_local)];
                }
                work[j] = dot;
            }
            for (int j = 0; j < ii; ++j) {
                double _Complex t = tau[idx] * work[j];

                for (int l = 0; l < rows; ++l) {
                    a[l + (j * lda_local)] =
                        zung2l_canonicalize(a[l + (j * lda_local)] - (t * a[l + (ii * lda_local)]));
                }
            }
        }
        for (int l = 0; l < rows - 1; ++l) {
            a[l + (ii * lda_local)] = zung2l_canonicalize(a[l + (ii * lda_local)] * (-tau[idx]));
        }
        a[(rows - 1) + (ii * lda_local)] = zung2l_canonicalize(1.0 - tau[idx]);
        for (int l = rows; l < m_local; ++l) {
            a[l + (ii * lda_local)] = zung2l_canonicalize(0.0);
        }
    }
}
