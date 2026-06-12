/* Test for cgetrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>

static void apply_pivots_c(int m, int n, float _Complex *a, int lda, const int *ipiv) {
    int minmn = (m < n) ? m : n;

    for (int k = 0; k < minmn; ++k) {
        int pivot = ipiv[k] - 1;

        if (pivot == k) {
            continue;
        }

        for (int col = 0; col < n; ++col) {
            int offset_a = k + (col * lda);
            int offset_b = pivot + (col * lda);
            float _Complex tmp = a[offset_a];
            a[offset_a] = a[offset_b];
            a[offset_b] = tmp;
        }
    }
}

static void build_lu_product_c(int m, int n, int lda, const float _Complex *lu, float _Complex *product) {
    int minmn = (m < n) ? m : n;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float _Complex sum = csetf(0.0F, 0.0F);

            for (int k = 0; k < minmn; ++k) {
                float _Complex l_val = csetf(0.0F, 0.0F);
                float _Complex u_val = csetf(0.0F, 0.0F);

                if (row == k) {
                    l_val = csetf(1.0F, 0.0F);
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

static void assert_matrix_close_c(const float _Complex *actual, const float _Complex *expected, int m, int n, int lda,
                                  float tol, const char *context) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char message[128];
            int offset = row + (col * lda);
            float diff = cabsf(actual[offset] - expected[offset]);
            float scale = 1.0F + cabsf(expected[offset]);

            snprintf(message, sizeof(message), "%s entry (%d,%d)", context, row, col);
            ASSERT_TRUE(diff <= tol * scale, message);
        }
    }
}

static void test_cgetrf_basic(void) {
    TEST_SUITE("cgetrf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
        int m0 = 0;
        int n0 = 0;
        int lda0 = 1;
        int ipiv0[1] = {0};
        int info0 = 0;
        cgetrf_(&m0, &n0, NULL, &lda0, ipiv0, &info0);
        ASSERT_TRUE(info0 == 0, "cgetrf_ smoke test (m=n=0)");
    }

    TEST_CASE("Reject invalid lda");
    {
        int m = 2;
        int n = 2;
        int lda = 1;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(3.0F, 0.0F), csetf(4.0F, 0.0F)};
        cgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, -4, "cgetrf_ rejects lda < max(1,m)");
    }

    TEST_CASE("Factorization reconstructs pivoted matrix");
    {
        int m = 3;
        int n = 3;
        int lda = 3;
        int info = 0;
        int ipiv[3] = {0, 0, 0};
        float _Complex a[9] = {csetf(1.0F, 1.0F),  csetf(3.0F, 4.0F),  csetf(0.5F, -0.5F),
                               csetf(2.0F, -1.0F), csetf(-1.0F, 2.0F), csetf(2.0F, 0.5F),
                               csetf(0.5F, 0.0F),  csetf(1.0F, -1.0F), csetf(3.0F, 0.0F)};
        float _Complex original[9];
        float _Complex pivoted[9];
        float _Complex reconstructed[9];

        memcpy(original, a, sizeof(a));
        cgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 0, "cgetrf_ factors nonsingular matrix");
        ASSERT_EQ_INT(ipiv[0], 2, "cgetrf_ first pivot selects largest complex entry");

        memcpy(pivoted, original, sizeof(original));
        apply_pivots_c(m, n, pivoted, lda, ipiv);
        build_lu_product_c(m, n, lda, a, reconstructed);
        assert_matrix_close_c(reconstructed, pivoted, m, n, lda, 2.0e-4F, "cgetrf_ reconstruction");
    }

    TEST_CASE("Singular matrix reports first zero pivot");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        int info = 0;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {csetf(1.0F, 0.0F), csetf(2.0F, 0.0F), csetf(2.0F, 0.0F), csetf(4.0F, 0.0F)};

        cgetrf_(&m, &n, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(info, 2, "cgetrf_ reports second pivot for rank-deficient matrix");
    }
}

int main(void) {
    srand(42);
    test_cgetrf_basic();
    print_test_summary("cgetrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
