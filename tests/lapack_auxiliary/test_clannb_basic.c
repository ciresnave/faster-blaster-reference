/* Test for clannb_ */
#include "../test_common.h"
#include <stdlib.h>

extern float clannb_(char *norm, int *n, int *kd, float *ab, int *ldab, float *work);

static void test_clannb_basic(void) {
    TEST_SUITE("clannb_ basic");

    TEST_CASE("returns the maximum element magnitude for norm M");
    {
        char norm = 'M';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float work[2] = {9.0F, 8.0F};
        float ab[8] = {
            3.0F, 4.0F,
            0.0F, 0.0F,
            1.0F, 0.0F,
            0.0F, 2.0F
        };

        float value = clannb_(&norm, &n, &kd, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-6F, "clannb_ M norm");
        ASSERT_EQ_FLT(work[0], 9.0F, 0.0F, "work[0] unchanged");
        ASSERT_EQ_FLT(work[1], 8.0F, 0.0F, "work[1] unchanged");
    }

    TEST_CASE("returns the maximum column sum for norms O and I, and Frobenius for F and E");
    {
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float work[2] = {0.0F, 0.0F};
        float ab[8] = {
            3.0F, 4.0F,
            0.0F, 0.0F,
            1.0F, 0.0F,
            0.0F, 2.0F
        };

        float one_value = clannb_(&one_norm, &n, &kd, ab, &ldab, work);
        float inf_value = clannb_(&inf_norm, &n, &kd, ab, &ldab, work);
        float frob_value = clannb_(&frob_norm, &n, &kd, ab, &ldab, work);
        float frob_alias_value = clannb_(&frob_alias, &n, &kd, ab, &ldab, work);

        ASSERT_EQ_FLT(one_value, 5.0F, 1.0e-6F, "clannb_ O norm");
        ASSERT_EQ_FLT(inf_value, 5.0F, 1.0e-6F, "clannb_ I norm");
        ASSERT_EQ_FLT(frob_value, sqrtf(30.0F), 1.0e-5F, "clannb_ F norm");
        ASSERT_EQ_FLT(frob_alias_value, sqrtf(30.0F), 1.0e-5F, "clannb_ E norm");
    }

    TEST_CASE("null required inputs return zero");
    {
        char norm = 'M';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float work[2] = {0.0F, 0.0F};
        float ab[8] = {0.0F};

        ASSERT_EQ_FLT(clannb_(NULL, &n, &kd, ab, &ldab, work), 0.0F, 0.0F, "null norm");
        ASSERT_EQ_FLT(clannb_(&norm, NULL, &kd, ab, &ldab, work), 0.0F, 0.0F, "null n");
        ASSERT_EQ_FLT(clannb_(&norm, &n, NULL, ab, &ldab, work), 0.0F, 0.0F, "null kd");
        ASSERT_EQ_FLT(clannb_(&norm, &n, &kd, NULL, &ldab, work), 0.0F, 0.0F, "null ab");
        ASSERT_EQ_FLT(clannb_(&norm, &n, &kd, ab, NULL, work), 0.0F, 0.0F, "null ldab");
    }
}

int main(void) {
    srand(42);
    test_clannb_basic();
    print_test_summary("clannb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
