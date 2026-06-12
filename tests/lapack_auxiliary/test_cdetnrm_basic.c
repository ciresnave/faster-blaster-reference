/* Test for cdetnrm_ */
#include "../test_common.h"
#include <stdlib.h>

extern void cdetnrm_(const int *n, const float *a, const int *lda, float *det);

static void test_cdetnrm_basic(void) {
    TEST_SUITE("cdetnrm_ basic");

    TEST_CASE("computes the magnitude of the diagonal product");
    {
        int n = 2;
        int lda = 2;
        float a[8] = {1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 0.0F, 3.0F, 4.0F};
        float det = 0.0F;

        cdetnrm_(&n, a, &lda, &det);
        ASSERT_EQ_FLT(det, 11.18034F, 1.0e-4F, "diagonal product magnitude");
    }

    TEST_CASE("uses only the active diagonal with padded leading dimensions");
    {
        int n = 2;
        int lda = 3;
        float a[12] = {1.0F, 2.0F, 70.0F, 70.0F, 90.0F, 90.0F, 8.0F, 6.0F, 3.0F, 4.0F, 80.0F, 80.0F};
        const float expected_a[12] = {1.0F, 2.0F, 70.0F, 70.0F, 90.0F, 90.0F, 8.0F, 6.0F, 3.0F, 4.0F, 80.0F, 80.0F};
        float det = 0.0F;

        cdetnrm_(&n, a, &lda, &det);

        ASSERT_EQ_FLT(det, 11.18034F, 1.0e-4F, "padded diagonal product magnitude");
        ASSERT_TRUE(compare_float_array(a, expected_a, 12, 0.0F), "padded input unchanged");
    }

    TEST_CASE("zero diagonal entry returns zero determinant norm");
    {
        int n = 2;
        int lda = 2;
        float a[8] = {1.0F, 2.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float det = -1.0F;

        cdetnrm_(&n, a, &lda, &det);

        ASSERT_EQ_FLT(det, 0.0F, 0.0F, "zero diagonal determinant norm");
    }

    TEST_CASE("empty matrix returns one with null-safe inputs");
    {
        int n = 0;
        int lda = 1;
        float det = -1.0F;

        cdetnrm_(&n, NULL, &lda, &det);
        ASSERT_EQ_FLT(det, 1.0F, 0.0F, "empty determinant norm");
    }
}

int main(void) {
    srand(42);
    test_cdetnrm_basic();
    print_test_summary("cdetnrm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
