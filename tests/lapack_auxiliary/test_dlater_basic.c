/* Tests for dlater_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlater_(int *n, double *a, int *lda);

static void test_dlater_basic(void) {
    TEST_SUITE("dlater_ basic");

    TEST_CASE("Fills the matrix with 1/(i+j+2) in column-major order");
    {
        int n = 3;
        int lda = 3;
        double a[9] = {0.0};

        dlater_(&n, a, &lda);

        ASSERT_EQ_DBL(a[0], 0.5, 1.0e-15, "dlater a(1,1)");
        ASSERT_EQ_DBL(a[1], 1.0 / 3.0, 1.0e-15, "dlater a(2,1)");
        ASSERT_EQ_DBL(a[2], 0.25, 1.0e-15, "dlater a(3,1)");
        ASSERT_EQ_DBL(a[3], 1.0 / 3.0, 1.0e-15, "dlater a(1,2)");
        ASSERT_EQ_DBL(a[4], 0.25, 1.0e-15, "dlater a(2,2)");
        ASSERT_EQ_DBL(a[5], 0.2, 1.0e-15, "dlater a(3,2)");
        ASSERT_EQ_DBL(a[6], 0.25, 1.0e-15, "dlater a(1,3)");
        ASSERT_EQ_DBL(a[7], 0.2, 1.0e-15, "dlater a(2,3)");
        ASSERT_EQ_DBL(a[8], 1.0 / 6.0, 1.0e-15, "dlater a(3,3)");
    }

    TEST_CASE("Leaves data unchanged when lda is too small");
    {
        int n = 3;
        int lda = 2;
        double a[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        dlater_(&n, a, &lda);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlater invalid lda keeps a0");
        ASSERT_EQ_DBL(a[3], 4.0, 0.0, "dlater invalid lda keeps a3");
        ASSERT_EQ_DBL(a[5], 6.0, 0.0, "dlater invalid lda keeps a5");
    }
}

int main(void) {
    srand(42);
    test_dlater_basic();
    print_test_summary("dlater_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
