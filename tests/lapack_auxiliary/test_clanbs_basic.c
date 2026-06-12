/* Deterministic tests for clanbs_. */
#include "../test_common.h"

extern float clanbs_(char *norm, char *uplo, int *n, int *kd, float *ab, int *ldab, float *work);

static void test_clanbs_basic(void) {
    TEST_SUITE("clanbs_ basic");

    TEST_CASE("diagonal-band storage returns the current M O and F norms");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char frob_norm = 'F';
        char upper = 'U';
        int n = 2;
        int kd = 0;
        int ldab = 1;
        float work[2] = {9.0F, 8.0F};
        float ab[4] = {3.0F, 4.0F, 0.0F, 2.0F};

        ASSERT_EQ_FLT(clanbs_(&max_norm, &upper, &n, &kd, ab, &ldab, work), 5.0F, 1.0e-6F, "clanbs_ M norm");
        ASSERT_EQ_FLT(clanbs_(&one_norm, &upper, &n, &kd, ab, &ldab, work), 5.0F, 1.0e-6F, "clanbs_ O norm");
        ASSERT_EQ_FLT(clanbs_(&frob_norm, &upper, &n, &kd, ab, &ldab, work), sqrtf(29.0F), 1.0e-5F, "clanbs_ F norm");
        ASSERT_EQ_FLT(work[0], 9.0F, 0.0F, "work[0] unchanged");
        ASSERT_EQ_FLT(work[1], 8.0F, 0.0F, "work[1] unchanged");
    }

    TEST_CASE("zero size and negative bandwidth return zero");
    {
        char norm = 'M';
        char upper = 'U';
        int zero_n = 0;
        int kd = 0;
        int negative_kd = -1;
        int ldab = 1;
        float work[1] = {0.0F};
        float ab[2] = {7.0F, 6.0F};

        ASSERT_EQ_FLT(clanbs_(&norm, &upper, &zero_n, &kd, ab, &ldab, work), 0.0F, 0.0F, "clanbs_ zero n");
        ASSERT_EQ_FLT(clanbs_(&norm, &upper, &zero_n, &negative_kd, ab, &ldab, work), 0.0F, 0.0F,
                      "clanbs_ negative kd");
    }
}

int main(void) {
    srand(42);
    test_clanbs_basic();
    print_test_summary("clanbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}