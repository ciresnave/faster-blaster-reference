/* Tests for dlarp_ */
#include "../test_common.h"

extern void dlarp_(int *j, double *v, int *incv, double *x, int *incx, double *c, double *s);

static void test_dlarp_basic(void) {
    TEST_SUITE("dlarp_ basic");

    TEST_CASE("applies the rotation across all j elements with strides");
    {
        int j = 3;
        int incv = 2;
        int incx = 2;
        double c = 0.6;
        double s = 0.8;
        double v[6] = {1.0, 91.0, -2.0, 92.0, 3.0, 93.0};
        double x[6] = {4.0, 81.0, 5.0, 82.0, -6.0, 83.0};

        dlarp_(&j, v, &incv, x, &incx, &c, &s);

        ASSERT_EQ_DBL(x[0], 3.2, 1.0e-12, "x[0] rotated");
        ASSERT_EQ_DBL(v[0], -2.6, 1.0e-12, "v[0] rotated");
        ASSERT_EQ_DBL(x[2], 1.4, 1.0e-12, "x[2] rotated");
        ASSERT_EQ_DBL(v[2], -5.2, 1.0e-12, "v[2] rotated");
        ASSERT_EQ_DBL(x[4], -1.2, 1.0e-12, "x[4] rotated");
        ASSERT_EQ_DBL(v[4], 6.6, 1.0e-12, "v[4] rotated");
        ASSERT_EQ_DBL(v[1], 91.0, 0.0, "v padding unchanged");
        ASSERT_EQ_DBL(v[3], 92.0, 0.0, "v second padding unchanged");
        ASSERT_EQ_DBL(v[5], 93.0, 0.0, "v third padding unchanged");
        ASSERT_EQ_DBL(x[1], 81.0, 0.0, "x padding unchanged");
        ASSERT_EQ_DBL(x[3], 82.0, 0.0, "x second padding unchanged");
        ASSERT_EQ_DBL(x[5], 83.0, 0.0, "x third padding unchanged");
    }

    TEST_CASE("quick return leaves inputs unchanged when j is not positive");
    {
        int j = 0;
        int incv = 1;
        int incx = 1;
        double c = 0.25;
        double s = -0.75;
        double v[3] = {7.0, 8.0, 9.0};
        double x[3] = {1.0, 2.0, 3.0};

        dlarp_(&j, v, &incv, x, &incx, &c, &s);

        ASSERT_EQ_DBL(v[0], 7.0, 0.0, "quick return keeps v[0]");
        ASSERT_EQ_DBL(v[2], 9.0, 0.0, "quick return keeps v[2]");
        ASSERT_EQ_DBL(x[0], 1.0, 0.0, "quick return keeps x[0]");
        ASSERT_EQ_DBL(x[2], 3.0, 0.0, "quick return keeps x[2]");
    }
}

int main(void) {
    test_dlarp_basic();
    print_test_summary("dlarp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
