/* Focused tests for dlasq1_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasq1_(int *n, double *d, double *e, double *work, int *info);

static void test_dlasq1_basic(void) {
    TEST_SUITE("dlasq1_ basic");

    TEST_CASE("Rejects negative N");
    {
        int n = -1;
        int info = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlasq1_(&n, d, e, work, &info);

        ASSERT_EQ_INT(info, -1, "dlasq1 invalid n");
    }

    TEST_CASE("Copies absolute diagonal values into WORK");
    {
        int n = 3;
        int info = -1;
        double d[3] = {-1.5, 2.0, -3.5};
        double e[3] = {-0.5, 1.0, -1.5};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dlasq1_(&n, d, e, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasq1 info");
        ASSERT_EQ_DBL(d[0], 1.5, 0.0, "dlasq1 abs d0");
        ASSERT_EQ_DBL(e[2], 1.5, 0.0, "dlasq1 abs e2");
        ASSERT_EQ_DBL(work[2], 3.5, 0.0, "dlasq1 work[2]");
    }
}

int main(void) {
    srand(42);
    test_dlasq1_basic();
    print_test_summary("dlasq1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
