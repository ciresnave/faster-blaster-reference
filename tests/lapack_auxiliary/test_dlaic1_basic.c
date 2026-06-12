/* Test for dlaic1_ */
#include "../test_common.h"
#include <stdio.h>

extern void dlaic1_(int *job, int *j, double *x, double *sest, double *w, double *gamma, double *sestpr, double *s,
                    double *c__);

static void test_dlaic1_basic(void) {
    TEST_SUITE("dlaic1_ basic");
    TEST_CASE("Largest singular value special case");
    {
        int job = 1;
        int j = 1;
        double x[1] = {1.0};
        double sest = 0.0;
        double w[1] = {3.0};
        double gamma = 4.0;
        double sestpr = -1.0;
        double s = 0.0;
        double c = 0.0;

        dlaic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_DBL(sestpr, 5.0, 1.0e-12, "largest sestpr");
        ASSERT_EQ_DBL(s, 0.6, 1.0e-12, "largest s");
        ASSERT_EQ_DBL(c, 0.8, 1.0e-12, "largest c");
    }

    TEST_CASE("Smallest singular value special case");
    {
        int job = 2;
        int j = 1;
        double x[1] = {1.0};
        double sest = 0.0;
        double w[1] = {3.0};
        double gamma = 4.0;
        double sestpr = -1.0;
        double s = 0.0;
        double c = 0.0;

        dlaic1_(&job, &j, x, &sest, w, &gamma, &sestpr, &s, &c);

        ASSERT_EQ_DBL(sestpr, 0.0, 1.0e-12, "smallest sestpr");
        ASSERT_EQ_DBL(s, -0.8, 1.0e-12, "smallest s");
        ASSERT_EQ_DBL(c, 0.6, 1.0e-12, "smallest c");
    }
}

int main(void) {
    srand(42);
    test_dlaic1_basic();
    print_test_summary("dlaic1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
