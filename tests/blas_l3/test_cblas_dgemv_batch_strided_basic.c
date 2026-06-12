#include "../test_common.h"

extern void cblas_dgemv_batch_strided(char trans, int m, int n, double alpha,
                                      const double *a, int lda, long long stridea,
                                      const double *x, int incx, long long stridex,
                                      double beta, double *y, int incy, long long stridey,
                                      int batch_count);

static void test_cblas_dgemv_batch_strided_basic(void) {
    TEST_SUITE("cblas_dgemv_batch_strided basic");

    TEST_CASE("unit stride updates every batch");
    {
        const double a[] = {1.0, 2.0, 3.0, 4.0,
                            2.0, 0.5, -1.0, 3.0};
        const double x[] = {1.0, -1.0,
                            4.0, 2.0};
        double y[] = {0.0, 0.0,
                      0.0, 0.0};
        const double expected[] = {-2.0, -2.0,
                                   6.0, 8.0};

        cblas_dgemv_batch_strided('N', 2, 2, 1.0, a, 2, 4LL, x, 1, 2LL, 0.0, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1.0E-12), "cblas_dgemv_batch_strided unit stride");
    }

    TEST_CASE("embedded subset updates respect explicit per-batch strides");
    {
        const double a[] = {1.0, 2.0, 3.0, 4.0, 99.0, 98.0,
                            2.0, 0.0, 1.0, -1.0, 97.0, 96.0};
        const double a_expected[] = {1.0, 2.0, 3.0, 4.0, 99.0, 98.0,
                                     2.0, 0.0, 1.0, -1.0, 97.0, 96.0};
        const double x[] = {1.0, 11.0, -1.0, 22.0,
                            2.0, 33.0, 3.0, 44.0};
        const double x_expected[] = {1.0, 11.0, -1.0, 22.0,
                                     2.0, 33.0, 3.0, 44.0};
        double y[] = {5.0, 11.0, 7.0, 22.0,
                      -4.0, 33.0, 1.0, 44.0};
        const double expected[] = {4.0, 11.0, 6.0, 22.0,
                                   -0.5, 33.0, -0.5, 44.0};

        cblas_dgemv_batch_strided('N', 2, 2, 0.5, a, 2, 6LL, x, 2, 4LL, 1.0, y, 2, 4LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(a, a_expected, 12, 0.0), "cblas_dgemv_batch_strided subset A unchanged");
        ASSERT_TRUE(compare_double_array_ieee(x, x_expected, 8, 0.0), "cblas_dgemv_batch_strided subset x unchanged");
        ASSERT_TRUE(compare_double_array(y, expected, 8, 1.0E-12), "cblas_dgemv_batch_strided subset y");
    }

    TEST_CASE("special IEEE values propagate through explicit batch strides");
    {
        const double a[] = {1.0, 99.0,
                            1.0, 98.0};
        const double x[] = {(double)NAN, 77.0,
                            (double)-INFINITY, 66.0};
        double y[] = {0.0, 55.0,
                      0.0, 44.0};
        const double expected[] = {(double)NAN, 55.0,
                                   (double)-INFINITY, 44.0};

        cblas_dgemv_batch_strided('N', 1, 1, 1.0, a, 1, 2LL, x, 1, 2LL, 0.0, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 0.0), "cblas_dgemv_batch_strided IEEE propagation");
    }

    TEST_CASE("alpha zero scales outputs without input buffers");
    {
        double y[] = {5.0, -6.0,
                      1.5, 2.0};
        const double expected[] = {-10.0, 12.0,
                                   -3.0, -4.0};

        cblas_dgemv_batch_strided('N', 2, 2, 0.0, NULL, 2, 0LL, NULL, 1, 0LL, -2.0, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_double_array(y, expected, 4, 1.0E-12), "cblas_dgemv_batch_strided alpha zero");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const double a[] = {1.0, 2.0, 3.0, 4.0,
                            2.0, 0.5, -1.0, 3.0};
        const double x[] = {1.0, 1.0,
                            2.0, -2.0};
        double y[] = {(double)NAN, -0.0,
                      (double)INFINITY, (double)-INFINITY};
        const double expected[] = {(double)NAN, -0.0,
                                   (double)INFINITY, (double)-INFINITY};

        cblas_dgemv_batch_strided('N', m, 2, 1.0, a, 2, 4LL, x, 1, 2LL, 1.0, y, 1, 2LL, 2);
        ASSERT_TRUE(compare_double_array_ieee(y, expected, 4, 0.0), "cblas_dgemv_batch_strided quick return");
    }
}

int main(void) {
    srand(42);
    test_cblas_dgemv_batch_strided_basic();
    print_test_summary("cblas_dgemv_batch_strided");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
