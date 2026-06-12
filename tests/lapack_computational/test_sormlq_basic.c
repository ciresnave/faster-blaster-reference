/* Deterministic tests for sormlq_. */
#include "../test_common.h"
#include <blas_reference.h>

static void sormlq_apply_expected_left_reflector(int start_row, int m, int n, float tau, const float *tail,
                                                 float *c, int ldc) {
    for (int column = 0; column < n; ++column) {
        float projection = c[start_row + column * ldc];

        for (int row = start_row + 1; row < m; ++row) {
            projection += tail[row - start_row - 1] * c[row + column * ldc];
        }

        projection *= tau;
        c[start_row + column * ldc] -= projection;
        for (int row = start_row + 1; row < m; ++row) {
            c[row + column * ldc] -= projection * tail[row - start_row - 1];
        }
    }
}

static void test_sormlq_basic(void) {
    TEST_SUITE("sormlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float tau[1] = {0.0F};
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int ldc = 2;
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormlq_ accepts zero tau");
        ASSERT_EQ_FLT(c[0], 1.0F, 1.0e-6F, "sormlq_ leaves c(0,0) unchanged when tau is zero");
        ASSERT_EQ_FLT(c[1], 3.0F, 1.0e-6F, "sormlq_ leaves c(1,0) unchanged when tau is zero");
        ASSERT_EQ_FLT(c[2], 2.0F, 1.0e-6F, "sormlq_ leaves c(0,1) unchanged when tau is zero");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "sormlq_ leaves c(1,1) unchanged when tau is zero");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        float a[2] = {0.0F, 0.0F};
        int lda = 1;
        float tau[1] = {2.0F};
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int ldc = 2;
        float work[2] = {0.0F, 0.0F};
        int lwork = 2;
        int info = -1;

        sormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormlq_ applies a reflector from the left");
        ASSERT_EQ_FLT(c[0], -1.0F, 1.0e-6F, "sormlq_ flips c(0,0)");
        ASSERT_EQ_FLT(c[1], 3.0F, 1.0e-6F, "sormlq_ preserves c(1,0)");
        ASSERT_EQ_FLT(c[2], -2.0F, 1.0e-6F, "sormlq_ flips c(0,1)");
        ASSERT_EQ_FLT(c[3], 4.0F, 1.0e-6F, "sormlq_ preserves c(1,1)");
    }

    TEST_CASE("Multiple left reflectors use LAPACK forward order");
    {
        char side = 'L';
        char trans = 'N';
        int m = 3;
        int n = 2;
        int k = 2;
        int lda = 2;
        int ldc = 3;
        int lwork = 2;
        int info = -1;
        float a[6] = {
            0.0F, 0.0F,
            1.0F, 0.0F,
            0.0F, 2.0F,
        };
        float tau[2] = {1.0F, 0.4F};
        float c[6] = {
            1.0F, 3.0F, 5.0F,
            2.0F, 4.0F, 6.0F,
        };
        float expected[6] = {
            1.0F, 3.0F, 5.0F,
            2.0F, 4.0F, 6.0F,
        };
        float work[2] = {0.0F, 0.0F};
        const float first_tail[2] = {1.0F, 0.0F};
        const float second_tail[1] = {2.0F};

        sormlq_apply_expected_left_reflector(0, m, n, tau[0], first_tail, expected, ldc);
        sormlq_apply_expected_left_reflector(1, m, n, tau[1], second_tail, expected, ldc);

        sormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sormlq_ multiple-reflector info");
        for (int index = 0; index < 6; ++index) {
            ASSERT_EQ_FLT(c[index], expected[index], 1.0e-6F, "sormlq_ multiple-reflector entry");
        }
    }
}

int main(void) {
    srand(42);
    test_sormlq_basic();
    print_test_summary("sormlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
