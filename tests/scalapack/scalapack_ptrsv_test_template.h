#ifndef SCALAPACK_PTRSV_FN
#error SCALAPACK_PTRSV_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRSV_LABEL
#error SCALAPACK_PTRSV_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRSV_TYPE
#error SCALAPACK_PTRSV_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRSV_ASSERT_EQ
#error SCALAPACK_PTRSV_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static SCALAPACK_PTRSV_TYPE triangular_dense_entry(int upper, int unit_diag, int row, int col,
                                                   const SCALAPACK_PTRSV_TYPE *a, int lda) {
    if (row == col) {
        return unit_diag ? SCALAPACK_PVALUE(1.0, 0.0) : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : SCALAPACK_PVALUE(0.0, 0.0);
    }

    return (row > col) ? a[row + (col * lda)] : SCALAPACK_PVALUE(0.0, 0.0);
}

static void gather_vector(const SCALAPACK_PTRSV_TYPE *x, int n, int incx, SCALAPACK_PTRSV_TYPE *dense) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int index = 0; index < n; ++index) {
        dense[index] = x[x_start + (index * incx)];
    }
}

static void scatter_vector(const SCALAPACK_PTRSV_TYPE *dense, int n, int incx, SCALAPACK_PTRSV_TYPE *x) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int index = 0; index < n; ++index) {
        x[x_start + (index * incx)] = dense[index];
    }
}

static void apply_operator(char uplo, char trans, char diag, int n, const SCALAPACK_PTRSV_TYPE *a, int lda,
                           const SCALAPACK_PTRSV_TYPE *x, int incx, SCALAPACK_PTRSV_TYPE *out_dense) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        SCALAPACK_PTRSV_TYPE sum = SCALAPACK_PVALUE(0.0, 0.0);

        for (int col = 0; col < n; ++col) {
            SCALAPACK_PTRSV_TYPE a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_dense_entry(upper, unit_diag, row, col, a, lda);
            } else {
                a_val = triangular_dense_entry(upper, unit_diag, col, row, a, lda);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        out_dense[row] = sum;
    }
}

static void test_unit_diagonal_ignores_stored_diagonal_and_offsets(void) {
    TEST_SUITE(SCALAPACK_PTRSV_LABEL " basic");
    TEST_CASE(SCALAPACK_PTRSV_LABEL ": unit diagonal ignores stored diagonal and offsets");

    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'U';
        int n = 3;
        int ia = 42;
        int ja = 24;
        int ix = 17;
        int jx = 19;
        int incx = 1;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descx[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        SCALAPACK_PTRSV_TYPE a[9] = {
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(7.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(-0.5, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRSV_TYPE rhs[3] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(-0.25, 0.0),
        };
        SCALAPACK_PTRSV_TYPE reconstructed[3];

        SCALAPACK_PTRSV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, rhs, &ix, &jx, descx, &incx);
        apply_operator(uplo, trans, diag, n, a, n, rhs, incx, reconstructed);

        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[0], SCALAPACK_PVALUE(1.0, 0.0), SCALAPACK_PTRSV_LABEL " reconstruct0");
        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[1], SCALAPACK_PVALUE(2.0, 0.0), SCALAPACK_PTRSV_LABEL " reconstruct1");
        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[2], SCALAPACK_PVALUE(-0.25, 0.0), SCALAPACK_PTRSV_LABEL " reconstruct2");
    }
}

static void test_lower_transpose_reconstructs_original_rhs(void) {
    TEST_CASE(SCALAPACK_PTRSV_LABEL ": lower transpose solve reconstructs original rhs");

    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        SCALAPACK_PTRSV_TYPE a[9] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(-1.0, 0.0),
            SCALAPACK_PVALUE(0.75, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(1.5, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
        };
        SCALAPACK_PTRSV_TYPE rhs[3] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(-1.5, 0.0),
            SCALAPACK_PVALUE(3.25, 0.0),
        };
        SCALAPACK_PTRSV_TYPE reconstructed[3];

        SCALAPACK_PTRSV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, rhs, &ix, &jx, descx, &incx);
        apply_operator(uplo, trans, diag, n, a, n, rhs, incx, reconstructed);

        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[0], SCALAPACK_PVALUE(2.0, 0.0), SCALAPACK_PTRSV_LABEL " lower transpose0");
        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[1], SCALAPACK_PVALUE(-1.5, 0.0), SCALAPACK_PTRSV_LABEL " lower transpose1");
        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[2], SCALAPACK_PVALUE(3.25, 0.0), SCALAPACK_PTRSV_LABEL " lower transpose2");
    }
}

static void test_negative_stride_reconstructs_original_rhs(void) {
    TEST_CASE(SCALAPACK_PTRSV_LABEL ": negative stride solve reconstructs original rhs");

    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int incx = -1;
        int desca[9] = {0};
        int descx[9] = {0};
        SCALAPACK_PTRSV_TYPE a[9] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(-0.5, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
        };
        SCALAPACK_PTRSV_TYPE dense_rhs[3] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 0.0),
            SCALAPACK_PVALUE(3.5, 0.0),
        };
        SCALAPACK_PTRSV_TYPE x_storage[3] = {
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
        };
        SCALAPACK_PTRSV_TYPE solved[3];
        SCALAPACK_PTRSV_TYPE reconstructed[3];

        scatter_vector(dense_rhs, n, incx, x_storage);
        SCALAPACK_PTRSV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x_storage, &ix, &jx, descx, &incx);
        gather_vector(x_storage, n, incx, solved);
        apply_operator(uplo, trans, diag, n, a, n, solved, 1, reconstructed);

        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[0], dense_rhs[0], SCALAPACK_PTRSV_LABEL " neg stride0");
        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[1], dense_rhs[1], SCALAPACK_PTRSV_LABEL " neg stride1");
        SCALAPACK_PTRSV_ASSERT_EQ(reconstructed[2], dense_rhs[2], SCALAPACK_PTRSV_LABEL " neg stride2");
    }
}

static void test_zero_length_quick_return_leaves_vector_unchanged(void) {
    TEST_CASE(SCALAPACK_PTRSV_LABEL ": n = 0 quick return leaves vector unchanged");

    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 0;
        int ia = 1;
        int ja = 1;
        int ix = 1;
        int jx = 1;
        int incx = 1;
        int desca[9] = {0};
        int descx[9] = {0};
        SCALAPACK_PTRSV_TYPE a[1] = {SCALAPACK_PVALUE(7.0, 0.0)};
        SCALAPACK_PTRSV_TYPE x[2] = {
            SCALAPACK_PVALUE(5.0, 1.0),
            SCALAPACK_PVALUE(-3.0, 2.0),
        };
        SCALAPACK_PTRSV_TYPE expected0 = x[0];
        SCALAPACK_PTRSV_TYPE expected1 = x[1];

        SCALAPACK_PTRSV_FN(&uplo, &trans, &diag, &n, a, &ia, &ja, desca, x, &ix, &jx, descx, &incx);

        SCALAPACK_PTRSV_ASSERT_EQ(x[0], expected0, SCALAPACK_PTRSV_LABEL " quick return0");
        SCALAPACK_PTRSV_ASSERT_EQ(x[1], expected1, SCALAPACK_PTRSV_LABEL " quick return1");
    }
}

int main(void) {
    reset_test_stats();
    test_unit_diagonal_ignores_stored_diagonal_and_offsets();
    test_lower_transpose_reconstructs_original_rhs();
    test_negative_stride_reconstructs_original_rhs();
    test_zero_length_quick_return_leaves_vector_unchanged();
    print_test_summary(SCALAPACK_PTRSV_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
