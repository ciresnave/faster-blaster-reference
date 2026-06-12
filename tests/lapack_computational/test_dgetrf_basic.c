/* Deterministic tests for dgetrf_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void apply_pivots_d(int m, int n, double *a, int lda, const int *ipiv) {
    int minmn = (m < n) ? m : n;

    for (int k = 0; k < minmn; ++k) {
        int pivot = ipiv[k] - 1;

        if (pivot == k) {
            continue;
        }

        for (int col = 0; col < n; ++col) {
            int offset_a = k + (col * lda);
            int offset_b = pivot + (col * lda);
            double tmp = a[offset_a];
            a[offset_a] = a[offset_b];
            a[offset_b] = tmp;
        }
    }
}

static void build_lu_product_d(int m, int n, int lda, const double *lu, double *product) {
    int minmn = (m < n) ? m : n;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;

            for (int k = 0; k < minmn; ++k) {
                double l_val = 0.0;
                double u_val = 0.0;

                if (row == k) {
                    l_val = 1.0;
                } else if (row > k) {
                    l_val = lu[row + (k * lda)];
                }

                if (k <= col) {
                    u_val = lu[k + (col * lda)];
                }

                sum += l_val * u_val;
            }

            product[row + (col * lda)] = sum;
        }
    }
}

static void assert_matrix_close_d(const double *actual, const double *expected, int m, int n, int lda, double tol,
                                  const char *context) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char message[128];
            int offset = row + (col * lda);

            snprintf(message, sizeof(message), "%s entry (%d,%d)", context, row, col);
            ASSERT_EQ_DBL(actual[offset], expected[offset], tol, message);
        }
    }
}

static void test_dgetrf_basic(void) {
    TEST_SUITE("dgetrf_ basic");

    TEST_CASE("Smoke test n=0 quick-return");
    {
        int m = 0;
        int n = 0;
        double A[1] = {0.0};
        int lda = 1;
        int ipiv = 0;
        int info = 0;

        dgetrf_(&m, &n, A, &lda, &ipiv, &info);
        ASSERT_TRUE(info == 0, "dgetrf_ smoke test (n=0)");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        int lda = 1;
        int info = 0;
        int ipiv[1] = {9};
        double a[1] = {5.0};

        dgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, -2, "dgetrf_ rejects negative n");
        ASSERT_EQ_INT(ipiv[0], 9, "dgetrf_ preserves pivots on negative n");
    }

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, -4, "dgetrf_ rejects lda < max(1,m)");
    }

    TEST_CASE("Factorization reconstructs pivoted matrix");
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        double a[9] = {1.0, 3.0, 0.5, 2.0, -1.0, 2.0, 0.5, 1.0, 3.0};
        double original[9];
        double pivoted[9];
        double reconstructed[9];

        memcpy(original, a, sizeof(a));
        dgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "dgetrf_ factors nonsingular matrix");
        ASSERT_EQ_INT(ipiv[0], 2, "dgetrf_ first pivot selects largest entry");

        memcpy(pivoted, original, sizeof(original));
        apply_pivots_d(m, n, pivoted, lda, ipiv);
        build_lu_product_d(m, n, lda, a, reconstructed);
        assert_matrix_close_d(reconstructed, pivoted, m, n, lda, 2.0e-12, "dgetrf_ reconstruction");
    }

    TEST_CASE("Singular matrix reports first zero pivot");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        double a[4] = {1.0, 2.0, 2.0, 4.0};

        dgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 2, "dgetrf_ reports second pivot for rank-deficient matrix");
    }
}

int main(void) {
    srand(42);
    test_dgetrf_basic();
    print_test_summary("dgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
