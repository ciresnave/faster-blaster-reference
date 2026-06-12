/* Tests for slancb_ */
#include "../test_common.h"

extern float slancb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);

static void test_slancb_basic(void) {
    TEST_SUITE("slancb_ basic");

    TEST_CASE("returns exact M O I and F norms for real band storage");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 3;
        float ab[9] = {1.0F, -2.0F, 3.0F, -4.0F, 5.0F, -6.0F, 7.0F, -8.0F, 9.0F};
        float work[3] = {10.0F, 11.0F, 12.0F};

        ASSERT_EQ_FLT(slancb_(&max_norm, &n, &kl, &ku, ab, &ldab, work), 8.0F, 1.0e-6F, "slancb M norm");
        ASSERT_EQ_FLT(slancb_(&one_norm, &n, &kl, &ku, ab, &ldab, work), 15.0F, 1.0e-6F, "slancb O norm");
        ASSERT_EQ_FLT(slancb_(&inf_norm, &n, &kl, &ku, ab, &ldab, work), 15.0F, 1.0e-6F, "slancb I norm");
        ASSERT_EQ_FLT(slancb_(&frob_norm, &n, &kl, &ku, ab, &ldab, work), sqrtf(203.0F), 1.0e-5F, "slancb F norm");
        ASSERT_EQ_FLT(ab[0], 1.0F, 0.0F, "ab[0] unchanged");
        ASSERT_EQ_FLT(ab[8], 9.0F, 0.0F, "ab[8] unchanged");
        ASSERT_EQ_FLT(work[0], 10.0F, 0.0F, "work[0] unchanged");
        ASSERT_EQ_FLT(work[2], 12.0F, 0.0F, "work[2] unchanged");
    }

    TEST_CASE("zero size returns zero and leaves buffers unchanged");
    {
        char norm = 'M';
        int n = 0;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        float ab[1] = {5.0F};
        float work[1] = {6.0F};

        ASSERT_EQ_FLT(slancb_(&norm, &n, &kl, &ku, ab, &ldab, work), 0.0F, 0.0F, "zero-size norm");

        ASSERT_EQ_FLT(ab[0], 5.0F, 0.0F, "zero-size ab unchanged");
        ASSERT_EQ_FLT(work[0], 6.0F, 0.0F, "zero-size work unchanged");
    }
}

int main(void) {
    test_slancb_basic();
    print_test_summary("slancb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
