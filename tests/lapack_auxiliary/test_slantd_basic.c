/* Tests for slantd_ */
#include "../test_common.h"

extern float slantd_(char *norm, int *n, float *d);

static void test_slantd_basic(void) {
    TEST_SUITE("slantd_ basic");

    TEST_CASE("returns exact M O I F and E norms on the diagonal");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 4;
        float d[4] = {1.0F, -5.5F, 3.25F, -4.0F};

        ASSERT_EQ_FLT(slantd_(&max_norm, &n, d), 5.5F, 1.0e-6F, "slantd max abs diagonal");
        ASSERT_EQ_FLT(slantd_(&one_norm, &n, d), 5.5F, 1.0e-6F, "slantd one norm");
        ASSERT_EQ_FLT(slantd_(&inf_norm, &n, d), 5.5F, 1.0e-6F, "slantd infinity norm");
        ASSERT_EQ_FLT(slantd_(&frob_norm, &n, d), sqrtf(57.8125F), 1.0e-6F, "slantd Frobenius norm");
        ASSERT_EQ_FLT(slantd_(&frob_alias, &n, d), sqrtf(57.8125F), 1.0e-6F, "slantd E norm alias");
        ASSERT_EQ_FLT(d[0], 1.0F, 0.0F, "slantd keeps d[0]");
        ASSERT_EQ_FLT(d[3], -4.0F, 0.0F, "slantd keeps d[3]");
    }

    TEST_CASE("zero size returns zero and leaves diagonal unchanged");
    {
        char norm = 'M';
        int n = 0;
        float d[3] = {7.0F, -2.0F, 9.0F};

        ASSERT_EQ_FLT(slantd_(&norm, &n, d), 0.0F, 0.0F, "slantd zero size");
        ASSERT_EQ_FLT(d[0], 7.0F, 0.0F, "slantd keeps d[0]");
        ASSERT_EQ_FLT(d[2], 9.0F, 0.0F, "slantd keeps d[2]");
    }
}

int main(void) {
    test_slantd_basic();
    print_test_summary("slantd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
