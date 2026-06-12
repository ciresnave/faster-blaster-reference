/* dtrsm_ex - Extended triangular solve. */
#include <blas_reference.h>

static int dtrsm_ex_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

static double dtrsm_ex_op_entry(const double *a, int lda, char transa, int row, int col) {
    return dtrsm_ex_lsame(transa, 'N') ? a[row + (col * lda)] : a[col + (row * lda)];
}

LAPACK_AUX FBR_EXPORT void dtrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double *alpha,
                                     double *a, int *lda, double *b, int *ldb, int *info) {
    int m_val;
    int n_val;
    int lda_val;
    int ldb_val;
    int side_left;
    int unit_diag;
    int op_upper;
    int a_order;

    if (!info) {
        return;
    }
    if (!side || !uplo || !transa || !diag || !m || !n || !alpha || !a || !lda || !b || !ldb) {
        *info = -1;
        return;
    }

    *info = 0;
    side_left = dtrsm_ex_lsame(*side, 'L');
    m_val = *m;
    n_val = *n;
    lda_val = *lda;
    ldb_val = *ldb;
    a_order = side_left ? m_val : n_val;
    unit_diag = dtrsm_ex_lsame(*diag, 'U');

    if (!side_left && !dtrsm_ex_lsame(*side, 'R')) {
        *info = -1;
        return;
    }
    if (!dtrsm_ex_lsame(*uplo, 'U') && !dtrsm_ex_lsame(*uplo, 'L')) {
        *info = -2;
        return;
    }
    if (!dtrsm_ex_lsame(*transa, 'N') && !dtrsm_ex_lsame(*transa, 'T') && !dtrsm_ex_lsame(*transa, 'C')) {
        *info = -3;
        return;
    }
    if (!unit_diag && !dtrsm_ex_lsame(*diag, 'N')) {
        *info = -4;
        return;
    }
    if (m_val < 0) {
        *info = -5;
        return;
    }
    if (n_val < 0) {
        *info = -6;
        return;
    }
    if (lda_val < ((a_order > 0) ? a_order : 1)) {
        *info = -9;
        return;
    }
    if (ldb_val < ((m_val > 0) ? m_val : 1)) {
        *info = -11;
        return;
    }
    if (m_val == 0 || n_val == 0) {
        return;
    }

    if (*alpha == 0.0) {
        for (int col = 0; col < n_val; ++col) {
            for (int row = 0; row < m_val; ++row) {
                b[row + (col * ldb_val)] = 0.0;
            }
        }
        return;
    }

    op_upper = dtrsm_ex_lsame(*transa, 'N') ? dtrsm_ex_lsame(*uplo, 'U') : dtrsm_ex_lsame(*uplo, 'L');

    if (side_left) {
        for (int col = 0; col < n_val; ++col) {
            if (op_upper) {
                for (int row = m_val - 1; row >= 0; --row) {
                    double temp = (*alpha) * b[row + (col * ldb_val)];

                    for (int k = row + 1; k < m_val; ++k) {
                        temp -= dtrsm_ex_op_entry(a, lda_val, *transa, row, k) * b[k + (col * ldb_val)];
                    }

                    if (!unit_diag) {
                        const double diagonal = dtrsm_ex_op_entry(a, lda_val, *transa, row, row);

                        if (diagonal == 0.0) {
                            *info = row + 1;
                            return;
                        }
                        temp /= diagonal;
                    }

                    b[row + (col * ldb_val)] = temp;
                }
            } else {
                for (int row = 0; row < m_val; ++row) {
                    double temp = (*alpha) * b[row + (col * ldb_val)];

                    for (int k = 0; k < row; ++k) {
                        temp -= dtrsm_ex_op_entry(a, lda_val, *transa, row, k) * b[k + (col * ldb_val)];
                    }

                    if (!unit_diag) {
                        const double diagonal = dtrsm_ex_op_entry(a, lda_val, *transa, row, row);

                        if (diagonal == 0.0) {
                            *info = row + 1;
                            return;
                        }
                        temp /= diagonal;
                    }

                    b[row + (col * ldb_val)] = temp;
                }
            }
        }
        return;
    }

    for (int row = 0; row < m_val; ++row) {
        if (op_upper) {
            for (int col = 0; col < n_val; ++col) {
                double temp = (*alpha) * b[row + (col * ldb_val)];

                for (int k = 0; k < col; ++k) {
                    temp -= b[row + (k * ldb_val)] * dtrsm_ex_op_entry(a, lda_val, *transa, k, col);
                }

                if (!unit_diag) {
                    const double diagonal = dtrsm_ex_op_entry(a, lda_val, *transa, col, col);

                    if (diagonal == 0.0) {
                        *info = col + 1;
                        return;
                    }
                    temp /= diagonal;
                }

                b[row + (col * ldb_val)] = temp;
            }
        } else {
            for (int col = n_val - 1; col >= 0; --col) {
                double temp = (*alpha) * b[row + (col * ldb_val)];

                for (int k = col + 1; k < n_val; ++k) {
                    temp -= b[row + (k * ldb_val)] * dtrsm_ex_op_entry(a, lda_val, *transa, k, col);
                }

                if (!unit_diag) {
                    const double diagonal = dtrsm_ex_op_entry(a, lda_val, *transa, col, col);

                    if (diagonal == 0.0) {
                        *info = col + 1;
                        return;
                    }
                    temp /= diagonal;
                }

                b[row + (col * ldb_val)] = temp;
            }
        }
    }
}
