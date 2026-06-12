/* Deterministic tests for slanbs_. */
#include "../test_common.h"

extern float slanbs_(const char *norm, const char *uplo, const int *n, const int *k, const float *ab, const int *ldab,
                     float *work);

static void test_slanbs_basic(void) {
    TEST_SUITE("slanbs_ basic");

    TEST_CASE("lower storage returns the current M F and I norms");
    {
        char max_norm = 'M';
        char frob_norm = 'F';
        char inf_norm = 'I';
        char lower = 'L';
        int n = 2;
        int k = 1;
        int ldab = 2;
        float work[2] = {9.0F, 8.0F};
        float ab[4] = {3.0F, 4.0F, 5.0F, 0.0F};

        ASSERT_EQ_FLT(slanbs_(&max_norm, &lower, &n, &k, ab, &ldab, work), 5.0F, 1.0e-6F, "slanbs_ M norm");
        ASSERT_EQ_FLT(slanbs_(&frob_norm, &lower, &n, &k, ab, &ldab, work), sqrtf(50.0F), 1.0e-5F, "slanbs_ F norm");
        ASSERT_EQ_FLT(slanbs_(&inf_norm, &lower, &n, &k, ab, &ldab, work), 9.0F, 1.0e-6F, "slanbs_ I norm");
        ASSERT_EQ_FLT(work[0], 9.0F, 0.0F, "work[0] unchanged");
        ASSERT_EQ_FLT(work[1], 8.0F, 0.0F, "work[1] unchanged");
    }

    TEST_CASE("upper storage max norm uses the upper-band branch");
    {
        char max_norm = 'M';
        char upper = 'U';
        int n = 2;
        int k = 1;
        int ldab = 2;
        float work[2] = {0.0F, 0.0F};
        float ab[4] = {99.0F, 3.0F, 4.0F, 5.0F};

        ASSERT_EQ_FLT(slanbs_(&max_norm, &upper, &n, &k, ab, &ldab, work), 5.0F, 1.0e-6F, "slanbs_ upper-band M norm");
    }

    TEST_CASE("zero size returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int k = 1;
        int ldab = 2;
        float work[1] = {0.0F};
        float ab[2] = {7.0F, 6.0F};

        ASSERT_EQ_FLT(slanbs_(&norm, &uplo, &n, &k, ab, &ldab, work), 0.0F, 0.0F, "slanbs_ zero size");
    }
}

int main(void) {
    srand(42);
    test_slanbs_basic();
    print_test_summary("slanbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}