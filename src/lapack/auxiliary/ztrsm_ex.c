/* ztrsm_ex - Extended triangular solve for double complex. */
#include "../../../include/complex_math_builtins.h"
#include "blas_complex.h"
#include <blas_reference.h>

static int ztrsm_ex_lsame(char lhs, char rhs) {
    if (lhs >= 'a' && lhs <= 'z') {
        lhs = (char)(lhs - ('a' - 'A'));
    }
    if (rhs >= 'a' && rhs <= 'z') {
        rhs = (char)(rhs - ('a' - 'A'));
    }
    return lhs == rhs;
}

static int ztrsm_ex_is_zero(double _Complex value) {
    return creal(value) == 0.0 && cimag(value) == 0.0;
}

static double _Complex ztrsm_ex_op_entry(const double _Complex *a, int lda, char transa, int row, int col) {
    if (ztrsm_ex_lsame(transa, 'N')) {
        return a[row + (col * lda)];
    }

    if (ztrsm_ex_lsame(transa, 'C')) {
        return conj(a[col + (row * lda)]);
    }

    return a[col + (row * lda)];
}

LAPACK_AUX FBR_EXPORT void ztrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n,
                                     double _Complex *alpha, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                                     int *info) {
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
    side_left = ztrsm_ex_lsame(*side, 'L');
    m_val = *m;
    n_val = *n;
    lda_val = *lda;
    ldb_val = *ldb;
    a_order = side_left ? m_val : n_val;
    unit_diag = ztrsm_ex_lsame(*diag, 'U');

    if (!side_left && !ztrsm_ex_lsame(*side, 'R')) {
        *info = -1;
        return;
    }
    if (!ztrsm_ex_lsame(*uplo, 'U') && !ztrsm_ex_lsame(*uplo, 'L')) {
        *info = -2;
        return;
    }
    if (!ztrsm_ex_lsame(*transa, 'N') && !ztrsm_ex_lsame(*transa, 'T') && !ztrsm_ex_lsame(*transa, 'C')) {
        *info = -3;
        return;
    }
    if (!unit_diag && !ztrsm_ex_lsame(*diag, 'N')) {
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

    if (ztrsm_ex_is_zero(*alpha)) {
        for (int col = 0; col < n_val; ++col) {
            for (int row = 0; row < m_val; ++row) {
                b[row + (col * ldb_val)] = cset(0.0, 0.0);
            }
        }
        return;
    }

    op_upper = ztrsm_ex_lsame(*transa, 'N') ? ztrsm_ex_lsame(*uplo, 'U') : ztrsm_ex_lsame(*uplo, 'L');

    if (side_left) {
        for (int col = 0; col < n_val; ++col) {
            if (op_upper) {
                for (int row = m_val - 1; row >= 0; --row) {
                    double _Complex temp = (*alpha) * b[row + (col * ldb_val)];

                    for (int k = row + 1; k < m_val; ++k) {
                        temp -= ztrsm_ex_op_entry(a, lda_val, *transa, row, k) * b[k + (col * ldb_val)];
                    }

                    if (!unit_diag) {
                        const double _Complex diagonal = ztrsm_ex_op_entry(a, lda_val, *transa, row, row);

                        if (ztrsm_ex_is_zero(diagonal)) {
                            *info = row + 1;
                            return;
                        }
                        temp /= diagonal;
                    }

                    b[row + (col * ldb_val)] = temp;
                }
            } else {
                for (int row = 0; row < m_val; ++row) {
                    double _Complex temp = (*alpha) * b[row + (col * ldb_val)];

                    for (int k = 0; k < row; ++k) {
                        temp -= ztrsm_ex_op_entry(a, lda_val, *transa, row, k) * b[k + (col * ldb_val)];
                    }

                    if (!unit_diag) {
                        const double _Complex diagonal = ztrsm_ex_op_entry(a, lda_val, *transa, row, row);

                        if (ztrsm_ex_is_zero(diagonal)) {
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
                double _Complex temp = (*alpha) * b[row + (col * ldb_val)];

                for (int k = 0; k < col; ++k) {
                    temp -= b[row + (k * ldb_val)] * ztrsm_ex_op_entry(a, lda_val, *transa, k, col);
                }

                if (!unit_diag) {
                    const double _Complex diagonal = ztrsm_ex_op_entry(a, lda_val, *transa, col, col);

                    if (ztrsm_ex_is_zero(diagonal)) {
                        *info = col + 1;
                        return;
                    }
                    temp /= diagonal;
                }

                b[row + (col * ldb_val)] = temp;
            }
        } else {
            for (int col = n_val - 1; col >= 0; --col) {
                double _Complex temp = (*alpha) * b[row + (col * ldb_val)];

                for (int k = col + 1; k < n_val; ++k) {
                    temp -= b[row + (k * ldb_val)] * ztrsm_ex_op_entry(a, lda_val, *transa, k, col);
                }

                if (!unit_diag) {
                    const double _Complex diagonal = ztrsm_ex_op_entry(a, lda_val, *transa, col, col);

                    if (ztrsm_ex_is_zero(diagonal)) {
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
