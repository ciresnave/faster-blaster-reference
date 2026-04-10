/* Tests for dlarf_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarf_(const char *side, const int *m, const int *n, const double *v, const int *incv, const double *tau, double *C, const int *ldc, double *work);

static void test_dlarf_basic(void) {
    TEST_SUITE("dlarf_ basic");

    TEST_CASE("Quick return for zero dimensions");
    {
        char side = 'L';
        int m = 0;
        int n = 0;
        int incv = 1;
        int ldc = 1;
        double tau = 1.0;

        dlarf_(&side, &m, &n, NULL, &incv, &tau, NULL, &ldc, NULL);
        ASSERT_TRUE(1, "dlarf_ quick return");
    }

    TEST_CASE("Apply left reflector");
    {
        char side = 'L';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {0.0, 0.0};

        dlarf_(&side, &m, &n, v, &incv, &tau, c, &ldc, work);

        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarf left c00");
        ASSERT_EQ_DBL(c[1], 2.0, 1.0e-12, "dlarf left c10");
        ASSERT_EQ_DBL(c[2], 0.0, 1.0e-12, "dlarf left c01");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dlarf left c11");
    }

    TEST_CASE("Apply right reflector and tau zero");
    {
        char side = 'R';
        int m = 2;
        int n = 2;
        int incv = 1;
        int ldc = 2;
        double v[2] = {1.0, 0.0};
        double tau = 1.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {0.0, 0.0};
        double unchanged[4] = {5.0, 6.0, 7.0, 8.0};
        double zero_tau = 0.0;

        dlarf_(&side, &m, &n, v, &incv, &tau, c, &ldc, work);
        dlarf_(&side, &m, &n, v, &incv, &zero_tau, unchanged, &ldc, work);

        ASSERT_EQ_DBL(c[0], 0.0, 1.0e-12, "dlarf right c00");
        ASSERT_EQ_DBL(c[1], 0.0, 1.0e-12, "dlarf right c10");
        ASSERT_EQ_DBL(c[2], 3.0, 1.0e-12, "dlarf right c01");
        ASSERT_EQ_DBL(c[3], 4.0, 1.0e-12, "dlarf right c11");
        ASSERT_EQ_DBL(unchanged[0], 5.0, 1.0e-12, "dlarf tau zero c00");
        ASSERT_EQ_DBL(unchanged[1], 6.0, 1.0e-12, "dlarf tau zero c10");
        ASSERT_EQ_DBL(unchanged[2], 7.0, 1.0e-12, "dlarf tau zero c01");
        ASSERT_EQ_DBL(unchanged[3], 8.0, 1.0e-12, "dlarf tau zero c11");
    }
}

int main(void) {
    srand(42);
    test_dlarf_basic();
    print_test_summary("dlarf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
