/* Test for zgetrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void apply_pivots_z(int m, int n, double _Complex *a, int lda, const int *ipiv) {
    int minmn = (m < n) ? m : n;

    for (int k = 0; k < minmn; ++k) {
        int pivot = ipiv[k] - 1;

        if (pivot == k) {
            continue;
        }

        for (int col = 0; col < n; ++col) {
            int offset_a = k + (col * lda);
            int offset_b = pivot + (col * lda);
            double _Complex tmp = a[offset_a];
            a[offset_a] = a[offset_b];
            a[offset_b] = tmp;
        }
    }
}

static void build_lu_product_z(int m, int n, int lda, const double _Complex *lu, double _Complex *product) {
    int minmn = (m < n) ? m : n;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double _Complex sum = cset(0.0, 0.0);

            for (int k = 0; k < minmn; ++k) {
                double _Complex l_val = cset(0.0, 0.0);
                double _Complex u_val = cset(0.0, 0.0);

                if (row == k) {
                    l_val = cset(1.0, 0.0);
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

static void assert_matrix_close_z(const double _Complex *actual, const double _Complex *expected, int m, int n, int lda,
                                  double tol, const char *context) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char message[128];
            int offset = row + (col * lda);
            double diff = cabs(actual[offset] - expected[offset]);
            double scale = 1.0 + cabs(expected[offset]);

            snprintf(message, sizeof(message), "%s entry (%d,%d)", context, row, col);
            ASSERT_TRUE(diff <= tol * scale, message);
        }
    }
}

static void test_zgetrf_basic(void) {
    TEST_SUITE("zgetrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int m0 = 0;
        int n0 = 0;
        int lda0 = 1;
        int ipiv0[1] = {0};
        int info0 = 0;
        zgetrf_(&m0, &n0, NULL, &lda0, ipiv0, &info0);
        ASSERT_TRUE(info0 == 0, "zgetrf_ smoke test (m=n=0)");
    }

    TEST_CASE("Reject invalid lda");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(3.0, 0.0), cset(4.0, 0.0)};
        zgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, -4, "zgetrf_ rejects lda < max(1,m)");
    }

    TEST_CASE("Factorization reconstructs pivoted matrix");
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        double _Complex a[9] = {cset(1.0, 1.0), cset(3.0, 4.0), cset(0.5, -0.5), cset(2.0, -1.0), cset(-1.0, 2.0),
                                cset(2.0, 0.5), cset(0.5, 0.0), cset(1.0, -1.0), cset(3.0, 0.0)};
        double _Complex original[9];
        double _Complex pivoted[9];
        double _Complex reconstructed[9];

        memcpy(original, a, sizeof(a));
        zgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "zgetrf_ factors nonsingular matrix");
        ASSERT_EQ_INT(ipiv[0], 2, "zgetrf_ first pivot selects largest complex entry");

        memcpy(pivoted, original, sizeof(original));
        apply_pivots_z(m, n, pivoted, lda, ipiv);
        build_lu_product_z(m, n, lda, a, reconstructed);
        assert_matrix_close_z(reconstructed, pivoted, m, n, lda, 2.0e-12, "zgetrf_ reconstruction");
    }

    TEST_CASE("Singular matrix reports first zero pivot");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        double _Complex a[4] = {cset(1.0, 0.0), cset(2.0, 0.0), cset(2.0, 0.0), cset(4.0, 0.0)};

        zgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 2, "zgetrf_ reports second pivot for rank-deficient matrix");
    }
}

int main(void) {
    srand(42);
    test_zgetrf_basic();
    print_test_summary("zgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
