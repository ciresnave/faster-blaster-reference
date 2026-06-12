/* Test for slannb_ */
#include "../test_common.h"

extern float slannb_(char *norm, int *n, int *k, float *ab, int *ldab, float *work);

static void test_slannb_basic(void) {
    TEST_SUITE("slannb_ basic");

    TEST_CASE("returns exact M O I F and E norms over the active symmetric band");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 3;
        int k = 1;
        int ldab = 2;
        float ab[6] = {1.0F, -2.0F, 3.0F, -4.0F, 5.0F, -6.0F};
        float work[3] = {7.0F, 8.0F, 9.0F};
        float work_one[3] = {0.0F, 0.0F, 0.0F};
        float work_inf[3] = {0.0F, 0.0F, 0.0F};

        ASSERT_EQ_FLT(slannb_(&max_norm, &n, &k, ab, &ldab, work), 5.0F, 1.0e-6F, "slannb active-band max norm");
        ASSERT_EQ_FLT(slannb_(&one_norm, &n, &k, ab, &ldab, work_one), 9.0F, 1.0e-6F, "slannb one norm");
        ASSERT_EQ_FLT(slannb_(&inf_norm, &n, &k, ab, &ldab, work_inf), 9.0F, 1.0e-6F, "slannb infinity norm");
        ASSERT_EQ_FLT(slannb_(&frob_norm, &n, &k, ab, &ldab, work), sqrtf(75.0F), 1.0e-6F, "slannb Frobenius norm");
        ASSERT_EQ_FLT(slannb_(&frob_alias, &n, &k, ab, &ldab, work), sqrtf(75.0F), 1.0e-6F, "slannb E norm alias");

        ASSERT_EQ_FLT(ab[0], 1.0F, 0.0F, "ab[0] unchanged");
        ASSERT_EQ_FLT(ab[5], -6.0F, 0.0F, "ab[5] unchanged");
        ASSERT_EQ_FLT(work[0], 7.0F, 0.0F, "work[0] unchanged");
        ASSERT_EQ_FLT(work[2], 9.0F, 0.0F, "work[2] unchanged");
    }

    TEST_CASE("zero size returns zero and leaves the buffers unchanged");
    {
        char norm = 'M';
        int n = 0;
        int k = 0;
        int ldab = 1;
        float ab[1] = {5.0F};
        float work[1] = {6.0F};

        ASSERT_EQ_FLT(slannb_(&norm, &n, &k, ab, &ldab, work), 0.0F, 0.0F, "slannb zero size");

        ASSERT_EQ_FLT(ab[0], 5.0F, 0.0F, "zero-size ab unchanged");
        ASSERT_EQ_FLT(work[0], 6.0F, 0.0F, "zero-size work unchanged");
    }
}

int main(void) {
    test_slannb_basic();
    print_test_summary("slannb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
