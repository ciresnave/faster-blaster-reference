/* Test for dlahd_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlahd_(int *m, int *n, double *d, double *scale, double *norm, int *info);

static void test_dlahd_basic(void) {
    TEST_SUITE("dlahd_ basic");

    TEST_CASE("fills d with ones and resets scale and norm");
    {
        int m = 3;
        int n = 2;
        double d[3] = {5.0, 6.0, 7.0};
        double scale = -1.0;
        double norm = 4.0;
        int info = -1;

        dlahd_(&m, &n, d, &scale, &norm, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(d[0], 1.0, 0.0, "d[0]");
        ASSERT_EQ_DBL(d[1], 1.0, 0.0, "d[1]");
        ASSERT_EQ_DBL(d[2], 1.0, 0.0, "d[2]");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "scale");
        ASSERT_EQ_DBL(norm, 0.0, 0.0, "norm");
    }

    TEST_CASE("reports invalid dimensions without modifying outputs");
    {
        int m = -1;
        int n = 2;
        double d[1] = {5.0};
        double scale = -1.0;
        double norm = 4.0;
        int info = 0;

        dlahd_(&m, &n, d, &scale, &norm, &info);
        ASSERT_EQ_INT(info, -1, "negative m info");
        ASSERT_EQ_DBL(d[0], 5.0, 0.0, "d unchanged");

        m = 1;
        n = -1;
        info = 0;
        dlahd_(&m, &n, d, &scale, &norm, &info);
        ASSERT_EQ_INT(info, -2, "negative n info");
    }
}

int main(void) {
    srand(42);
    test_dlahd_basic();
    print_test_summary("dlahd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
