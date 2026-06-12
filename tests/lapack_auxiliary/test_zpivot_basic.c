/* Test for zpivot_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zpivot_(const int *n, double *a, const int *lda, const int *ipiv);

static void test_zpivot_basic(void) {
    TEST_SUITE("zpivot_ basic");

    TEST_CASE("applies successive complex row swaps in column-major storage");
    {
        int n = 2;
        int lda = 2;
        int ipiv[2] = {2, 2};
        double a[8] = {1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 0.0};

        zpivot_(&n, a, &lda, ipiv);
        ASSERT_EQ_DBL(a[0], 2.0, 0.0, "col 0 row 0 real");
        ASSERT_EQ_DBL(a[1], 0.0, 0.0, "col 0 row 0 imag");
        ASSERT_EQ_DBL(a[2], 1.0, 0.0, "col 0 row 1 real");
        ASSERT_EQ_DBL(a[4], 4.0, 0.0, "col 1 row 0 real");
        ASSERT_EQ_DBL(a[6], 3.0, 0.0, "col 1 row 1 real");
    }

    TEST_CASE("non-positive n leaves matrix unchanged");
    {
        int n = 0;
        int lda = 1;
        int ipiv[1] = {1};
        double a[2] = {8.0, 9.0};

        zpivot_(&n, a, &lda, ipiv);
        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "zero n quick return real");
        ASSERT_EQ_DBL(a[1], 9.0, 0.0, "zero n quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zpivot_basic();
    print_test_summary("zpivot_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
