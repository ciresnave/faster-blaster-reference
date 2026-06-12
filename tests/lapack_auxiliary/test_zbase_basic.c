/* Test for zbase_ */
#include "../test_common.h"
#include <stdlib.h>

extern void zbase_(int *n, double *a, int *lda, int *info);

static void test_zbase_basic(void) {
    TEST_SUITE("zbase_ basic");

    TEST_CASE("builds a complex identity matrix");
    {
        int n = 2;
        int lda = 2;
        int info = -1;
        double a[8] = {9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0};

        zbase_(&n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "a(0,0) real");
        ASSERT_EQ_DBL(a[1], 0.0, 0.0, "a(0,0) imag");
        ASSERT_EQ_DBL(a[2], 0.0, 0.0, "a(1,0) real");
        ASSERT_EQ_DBL(a[3], 0.0, 0.0, "a(1,0) imag");
        ASSERT_EQ_DBL(a[4], 0.0, 0.0, "a(0,1) real");
        ASSERT_EQ_DBL(a[5], 0.0, 0.0, "a(0,1) imag");
        ASSERT_EQ_DBL(a[6], 1.0, 0.0, "a(1,1) real");
        ASSERT_EQ_DBL(a[7], 0.0, 0.0, "a(1,1) imag");
    }

    TEST_CASE("zero dimension leaves the buffer unchanged and clears info");
    {
        int n = 0;
        int lda = 1;
        int info = -1;
        double a[2] = {5.0, 6.0};

        zbase_(&n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zero-size info");
        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "zero-size preserves real part");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "zero-size preserves imag part");
    }

    TEST_CASE("null matrix pointer reports the local sentinel error");
    {
        int n = 2;
        int lda = 2;
        int info = 0;

        zbase_(&n, NULL, &lda, &info);

        ASSERT_EQ_INT(info, -1, "null matrix info");
    }
}

int main(void) {
    srand(42);
    test_zbase_basic();
    print_test_summary("zbase_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
