/* Tests for dlantd_ */
#include "../test_common.h"

extern double dlantd_(char *norm, int *n, double *d);

static void test_dlantd_basic(void) {
    TEST_SUITE("dlantd_ basic");

    TEST_CASE("returns exact M O I F and E norms on the diagonal");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 4;
        double d[4] = {1.0, -5.5, 3.25, -4.0};

        ASSERT_EQ_DBL(dlantd_(&max_norm, &n, d), 5.5, 1.0e-12, "dlantd max abs diagonal");
        ASSERT_EQ_DBL(dlantd_(&one_norm, &n, d), 5.5, 1.0e-12, "dlantd one norm");
        ASSERT_EQ_DBL(dlantd_(&inf_norm, &n, d), 5.5, 1.0e-12, "dlantd infinity norm");
        ASSERT_EQ_DBL(dlantd_(&frob_norm, &n, d), sqrt(57.8125), 1.0e-12, "dlantd Frobenius norm");
        ASSERT_EQ_DBL(dlantd_(&frob_alias, &n, d), sqrt(57.8125), 1.0e-12, "dlantd E norm alias");
        ASSERT_EQ_DBL(d[0], 1.0, 0.0, "dlantd keeps d[0]");
        ASSERT_EQ_DBL(d[3], -4.0, 0.0, "dlantd keeps d[3]");
    }

    TEST_CASE("zero size returns zero and leaves diagonal unchanged");
    {
        char norm = 'M';
        int n = 0;
        double d[3] = {7.0, -2.0, 9.0};

        ASSERT_EQ_DBL(dlantd_(&norm, &n, d), 0.0, 0.0, "dlantd zero size");
        ASSERT_EQ_DBL(d[0], 7.0, 0.0, "dlantd keeps d[0]");
        ASSERT_EQ_DBL(d[2], 9.0, 0.0, "dlantd keeps d[2]");
    }
}

int main(void) {
    test_dlantd_basic();
    print_test_summary("dlantd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
