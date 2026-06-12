/* Test for zdetnrm_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zdetnrm_(const int *n, const double *a, const int *lda, double *det);

static void test_zdetnrm_basic(void) {
    TEST_SUITE("zdetnrm_ basic");

    TEST_CASE("computes the magnitude of the diagonal product");
    {
        int n = 2;
        int lda = 2;
        double a[8] = {1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 3.0, 4.0};
        double det = 0.0;

        zdetnrm_(&n, a, &lda, &det);
        ASSERT_EQ_DBL(det, 11.180339887498949, 1.0e-12, "diagonal product magnitude");
    }

    TEST_CASE("uses only the active diagonal with padded leading dimensions");
    {
        int n = 2;
        int lda = 3;
        double a[12] = {1.0, 2.0, 70.0, 70.0, 90.0, 90.0, 8.0, 6.0, 3.0, 4.0, 80.0, 80.0};
        const double expected_a[12] = {1.0, 2.0, 70.0, 70.0, 90.0, 90.0, 8.0, 6.0, 3.0, 4.0, 80.0, 80.0};
        double det = 0.0;

        zdetnrm_(&n, a, &lda, &det);

        ASSERT_EQ_DBL(det, 11.180339887498949, 1.0e-12, "padded diagonal product magnitude");
        ASSERT_TRUE(compare_double_array(a, expected_a, 12, 0.0), "padded input unchanged");
    }

    TEST_CASE("zero diagonal entry returns zero determinant norm");
    {
        int n = 2;
        int lda = 2;
        double a[8] = {1.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double det = -1.0;

        zdetnrm_(&n, a, &lda, &det);

        ASSERT_EQ_DBL(det, 0.0, 0.0, "zero diagonal determinant norm");
    }

    TEST_CASE("empty matrix returns one with null-safe inputs");
    {
        int n = 0;
        int lda = 1;
        double det = -1.0;

        zdetnrm_(&n, NULL, &lda, &det);
        ASSERT_EQ_DBL(det, 1.0, 0.0, "empty determinant norm");
    }
}

int main(void) {
    srand(42);
    test_zdetnrm_basic();
    print_test_summary("zdetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
