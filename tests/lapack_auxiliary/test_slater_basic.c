/* Tests for slater_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slater_(int *n, float *a, int *lda);

static void test_slater_basic(void) {
    TEST_SUITE("slater_ basic");

    TEST_CASE("Fills the matrix with 1/(i+j+2) in column-major order");
    {
        int n = 3;
        int lda = 3;
        float a[9] = {0.0F};

        slater_(&n, a, &lda);

        ASSERT_EQ_FLT(a[0], 0.5F, 1.0e-7F, "slater a(1,1)");
        ASSERT_EQ_FLT(a[1], 1.0F / 3.0F, 1.0e-7F, "slater a(2,1)");
        ASSERT_EQ_FLT(a[2], 0.25F, 1.0e-7F, "slater a(3,1)");
        ASSERT_EQ_FLT(a[3], 1.0F / 3.0F, 1.0e-7F, "slater a(1,2)");
        ASSERT_EQ_FLT(a[4], 0.25F, 1.0e-7F, "slater a(2,2)");
        ASSERT_EQ_FLT(a[5], 0.2F, 1.0e-7F, "slater a(3,2)");
        ASSERT_EQ_FLT(a[6], 0.25F, 1.0e-7F, "slater a(1,3)");
        ASSERT_EQ_FLT(a[7], 0.2F, 1.0e-7F, "slater a(2,3)");
        ASSERT_EQ_FLT(a[8], 1.0F / 6.0F, 1.0e-7F, "slater a(3,3)");
    }

    TEST_CASE("Leaves data unchanged when lda is too small");
    {
        int n = 3;
        int lda = 2;
        float a[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};

        slater_(&n, a, &lda);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slater invalid lda keeps a0");
        ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "slater invalid lda keeps a3");
        ASSERT_EQ_FLT(a[5], 6.0F, 0.0F, "slater invalid lda keeps a5");
    }
}

int main(void) {
    srand(42);
    test_slater_basic();
    print_test_summary("slater_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
