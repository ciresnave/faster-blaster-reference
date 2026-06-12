#include "../test_common.h"

extern void cblas_dgemv_batch(char trans, int m, int n, double alpha,
                              const double **a, int lda, const double **x, int incx,
                              double beta, double **y, int incy, int batch_count);

static void test_cblas_dgemv_batch_basic(void) {
    TEST_SUITE("cblas_dgemv_batch basic");

    TEST_CASE("unit stride updates every batch");
    {
        const double a0[] = {1.0, 2.0, 3.0, 4.0};
        const double a1[] = {2.0, 0.5, -1.0, 3.0};
        const double x0[] = {1.0, -1.0};
        const double x1[] = {4.0, 2.0};
        double y0[] = {0.0, 0.0};
        double y1[] = {0.0, 0.0};
        const double expected0[] = {-2.0, -2.0};
        const double expected1[] = {6.0, 8.0};
        const double *ap[] = {a0, a1};
        const double *xp[] = {x0, x1};
        double *yp[] = {y0, y1};

        cblas_dgemv_batch('N', 2, 2, 1.0, ap, 2, xp, 1, 0.0, yp, 1, 2);
        ASSERT_TRUE(compare_double_array(y0, expected0, 2, 1.0E-12), "cblas_dgemv_batch unit stride batch0");
        ASSERT_TRUE(compare_double_array(y1, expected1, 2, 1.0E-12), "cblas_dgemv_batch unit stride batch1");
    }

    TEST_CASE("embedded subset updates respect per-batch strides");
    {
        const double a0[] = {1.0, 2.0, 3.0, 4.0};
        const double a1[] = {2.0, 0.0, 1.0, -1.0};
        const double x0[] = {1.0, 99.0, -1.0, 88.0};
        const double x1[] = {2.0, 77.0, 3.0, 66.0};
        double y0[] = {5.0, 11.0, 7.0, 22.0};
        double y1[] = {-4.0, 33.0, 1.0, 44.0};
        const double expected0[] = {4.0, 11.0, 6.0, 22.0};
        const double expected1[] = {-0.5, 33.0, -0.5, 44.0};
        const double *ap[] = {a0, a1};
        const double *xp[] = {x0, x1};
        double *yp[] = {y0, y1};

        cblas_dgemv_batch('N', 2, 2, 0.5, ap, 2, xp, 2, 1.0, yp, 2, 2);
        ASSERT_TRUE(compare_double_array(y0, expected0, 4, 1.0E-12), "cblas_dgemv_batch subset batch0");
        ASSERT_TRUE(compare_double_array(y1, expected1, 4, 1.0E-12), "cblas_dgemv_batch subset batch1");
    }

    TEST_CASE("special IEEE values propagate through the batch kernel");
    {
        const double a0[] = {1.0};
        const double a1[] = {1.0};
        const double x0[] = {(double)NAN};
        const double x1[] = {(double)-INFINITY};
        double y0[] = {0.0};
        double y1[] = {0.0};
        const double expected0[] = {(double)NAN};
        const double expected1[] = {(double)-INFINITY};
        const double *ap[] = {a0, a1};
        const double *xp[] = {x0, x1};
        double *yp[] = {y0, y1};

        cblas_dgemv_batch('N', 1, 1, 1.0, ap, 1, xp, 1, 0.0, yp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(y0, expected0, 1, 0.0), "cblas_dgemv_batch IEEE batch0");
        ASSERT_TRUE(compare_double_array_ieee(y1, expected1, 1, 0.0), "cblas_dgemv_batch IEEE batch1");
    }

    TEST_CASE("alpha zero scales outputs without input batches");
    {
        double y0[] = {5.0, -6.0};
        double y1[] = {1.5, 2.0};
        const double expected0[] = {-10.0, 12.0};
        const double expected1[] = {-3.0, -4.0};
        double *yp[] = {y0, y1};

        cblas_dgemv_batch('N', 2, 2, 0.0, NULL, 2, NULL, 1, -2.0, yp, 1, 2);
        ASSERT_TRUE(compare_double_array(y0, expected0, 2, 1.0E-12), "cblas_dgemv_batch alpha zero batch0");
        ASSERT_TRUE(compare_double_array(y1, expected1, 2, 1.0E-12), "cblas_dgemv_batch alpha zero batch1");
    }

    TEST_CASE("m = 0 quick return leaves all batches unchanged");
    {
        int m = 0;
        const double a0[] = {1.0, 2.0, 3.0, 4.0};
        const double a1[] = {2.0, 0.5, -1.0, 3.0};
        const double x0[] = {1.0, 1.0};
        const double x1[] = {2.0, -2.0};
        double y0[] = {(double)NAN, -0.0};
        double y1[] = {(double)INFINITY, (double)-INFINITY};
        const double expected0[] = {(double)NAN, -0.0};
        const double expected1[] = {(double)INFINITY, (double)-INFINITY};
        const double *ap[] = {a0, a1};
        const double *xp[] = {x0, x1};
        double *yp[] = {y0, y1};

        cblas_dgemv_batch('N', m, 2, 1.0, ap, 2, xp, 1, 1.0, yp, 1, 2);
        ASSERT_TRUE(compare_double_array_ieee(y0, expected0, 2, 0.0), "cblas_dgemv_batch quick return batch0");
        ASSERT_TRUE(compare_double_array_ieee(y1, expected1, 2, 0.0), "cblas_dgemv_batch quick return batch1");
    }
}

int main(void) {
    srand(42);
    test_cblas_dgemv_batch_basic();
    print_test_summary("cblas_dgemv_batch");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
