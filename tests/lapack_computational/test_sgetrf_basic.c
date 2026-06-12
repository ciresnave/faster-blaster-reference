/* Deterministic tests for sgetrf_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void apply_pivots_s(int m, int n, float *a, int lda, const int *ipiv) {
    int minmn = (m < n) ? m : n;

    for (int k = 0; k < minmn; ++k) {
        int pivot = ipiv[k] - 1;

        if (pivot == k) {
            continue;
        }

        for (int col = 0; col < n; ++col) {
            int offset_a = k + (col * lda);
            int offset_b = pivot + (col * lda);
            float tmp = a[offset_a];
            a[offset_a] = a[offset_b];
            a[offset_b] = tmp;
        }
    }
}

static void build_lu_product_s(int m, int n, int lda, const float *lu, float *product) {
    int minmn = (m < n) ? m : n;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            for (int k = 0; k < minmn; ++k) {
                float l_val = 0.0F;
                float u_val = 0.0F;

                if (row == k) {
                    l_val = 1.0F;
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

static void assert_matrix_close_s(const float *actual, const float *expected, int m, int n, int lda, float tol,
                                  const char *context) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char message[128];
            int offset = row + (col * lda);

            snprintf(message, sizeof(message), "%s entry (%d,%d)", context, row, col);
            ASSERT_EQ_FLT(actual[offset], expected[offset], tol, message);
        }
    }
}

static void test_sgetrf_basic(void) {
    TEST_SUITE("sgetrf_ basic");

    TEST_CASE("Smoke test n=0 quick-return");
    {
        int m = 0;
        int n = 0;
        float a[1] = {0.0F};
        int lda = 1;
        int ipiv = 0;
        int info = 0;

        sgetrf_(&m, &n, a, &lda, &ipiv, &info);
        ASSERT_TRUE(info == 0, "sgetrf_ smoke test (n=0)");
    }

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int info = 0;
        int ipiv[1] = {7};
        float a[1] = {3.0F};

        sgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, -1, "sgetrf_ rejects negative m");
        ASSERT_EQ_INT(ipiv[0], 7, "sgetrf_ preserves pivots on negative m");
    }

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        sgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, -4, "sgetrf_ rejects lda < max(1,m)");
    }

    TEST_CASE("Factorization reconstructs pivoted matrix");
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        float a[9] = {1.0F, 3.0F, 0.5F, 2.0F, -1.0F, 2.0F, 0.5F, 1.0F, 3.0F};
        float original[9];
        float pivoted[9];
        float reconstructed[9];

        memcpy(original, a, sizeof(a));
        sgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "sgetrf_ factors nonsingular matrix");
        ASSERT_EQ_INT(ipiv[0], 2, "sgetrf_ first pivot selects largest entry");

        memcpy(pivoted, original, sizeof(original));
        apply_pivots_s(m, n, pivoted, lda, ipiv);
        build_lu_product_s(m, n, lda, a, reconstructed);
        assert_matrix_close_s(reconstructed, pivoted, m, n, lda, 2.0e-4F, "sgetrf_ reconstruction");
    }

    TEST_CASE("Singular matrix reports first zero pivot");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        float a[4] = {1.0F, 2.0F, 2.0F, 4.0F};

        sgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 2, "sgetrf_ reports second pivot for rank-deficient matrix");
    }
}

int main(void) {
    srand(42);
    test_sgetrf_basic();
    print_test_summary("sgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
