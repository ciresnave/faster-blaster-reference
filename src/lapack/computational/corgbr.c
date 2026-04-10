/* Generate unitary matrix from bidiagonal reduction. */
#include <blas_reference.h>

extern void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                    int *lwork, int *info);
extern void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda,
                                      float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    int m_val = *m;
    int n_val = *n;
    int k_val = *k;
    int lda_val = *lda;
    int lwork_val = *lwork;
    int want_q = (vect[0] == 'Q' || vect[0] == 'q');
    int want_p = (vect[0] == 'P' || vect[0] == 'p');
    int lwkopt;

    if (want_q) {
        lwkopt = n_val > 1 ? n_val : 1;
    } else {
        lwkopt = m_val > 1 ? m_val : 1;
    }

    *info = 0;

    if (!want_q && !want_p) {
        *info = -1;
        return;
    }
    if (m_val < 0) {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (k_val < 0) {
        *info = -4;
        return;
    }
    if (want_q && m_val < n_val) {
        *info = -2;
        return;
    }
    if (want_p && n_val < m_val) {
        *info = -3;
        return;
    }
    if ((want_q && k_val > n_val) || (want_p && k_val > m_val)) {
        *info = -4;
        return;
    }
    if (lda_val < (m_val > 1 ? m_val : 1)) {
        *info = -6;
        return;
    }
    if (lwork_val == -1) {
        work[0] = (float _Complex)lwkopt;
        return;
    }
    if (lwork_val < lwkopt) {
        *info = -9;
        return;
    }

    work[0] = (float _Complex)lwkopt;

    if (m_val == 0 || n_val == 0) {
        return;
    }

    if (k_val == 0) {
        for (int column = 0; column < n_val; ++column) {
            for (int row = 0; row < m_val; ++row) {
                a[row + (column * lda_val)] = (row == column) ? 1.0f : 0.0f;
            }
        }
        return;
    }

    if (want_q) {
        cungqr_(m, n, k, a, lda, tau, work, lwork, info);
    } else {
        cunglq_(m, n, k, a, lda, tau, work, lwork, info);
    }
}
