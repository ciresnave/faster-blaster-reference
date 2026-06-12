/* Deterministic tests for dormlq_. */
#include "../test_common.h"
#include <blas_reference.h>

static void dormlq_apply_expected_left_reflector(int start_row, int m, int n, double tau, const double *tail,
                                                 double *c, int ldc) {
    for (int column = 0; column < n; ++column) {
        double projection = c[start_row + column * ldc];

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

static void test_dormlq_basic(void) {
    TEST_SUITE("dormlq_ basic");

    TEST_CASE("Zero tau leaves matrix unchanged");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double tau[1] = {0.0};
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        int ldc = 2;
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormlq_ accepts zero tau");
        ASSERT_EQ_DBL(c[0], 1.0, 1.0e-12, "dormlq_ leaves c(0,0) unchanged when tau is zero");
        ASSERT_EQ_DBL(c[1], 3.0, 1.0e-12, "dormlq_ leaves c(1,0) unchanged when tau is zero");
        ASSERT_EQ_DBL(c[2], 2.0, 1.0e-12, "dormlq_ leaves c(0,1) unchanged when tau is zero");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dormlq_ leaves c(1,1) unchanged when tau is zero");
    }

    TEST_CASE("Single reflector flips first row");
    {
        char side = 'L';
        char trans = 'N';
        int m = 2;
        int n = 2;
        int k = 1;
        double a[2] = {0.0, 0.0};
        int lda = 1;
        double tau[1] = {2.0};
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        int ldc = 2;
        double work[2] = {0.0, 0.0};
        int lwork = 2;
        int info = -1;

        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormlq_ applies a reflector from the left");
        ASSERT_EQ_DBL(c[0], -1.0, 1.0e-12, "dormlq_ flips c(0,0)");
        ASSERT_EQ_DBL(c[1], 3.0, 1.0e-12, "dormlq_ preserves c(1,0)");
        ASSERT_EQ_DBL(c[2], -2.0, 1.0e-12, "dormlq_ flips c(0,1)");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dormlq_ preserves c(1,1)");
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
        double a[6] = {
            0.0, 0.0,
            1.0, 0.0,
            0.0, 2.0,
        };
        double tau[2] = {1.0, 0.4};
        double c[6] = {
            1.0, 3.0, 5.0,
            2.0, 4.0, 6.0,
        };
        double expected[6] = {
            1.0, 3.0, 5.0,
            2.0, 4.0, 6.0,
        };
        double work[2] = {0.0, 0.0};
        const double first_tail[2] = {1.0, 0.0};
        const double second_tail[1] = {2.0};

        dormlq_apply_expected_left_reflector(0, m, n, tau[0], first_tail, expected, ldc);
        dormlq_apply_expected_left_reflector(1, m, n, tau[1], second_tail, expected, ldc);

        dormlq_(&side, &trans, &m, &n, &k, a, &lda, tau, c, &ldc, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dormlq_ multiple-reflector info");
        for (int index = 0; index < 6; ++index) {
            ASSERT_EQ_DBL(c[index], expected[index], 1.0e-12, "dormlq_ multiple-reflector entry");
        }
    }
}

int main(void) {
    srand(42);
    test_dormlq_basic();
    print_test_summary("dormlq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
