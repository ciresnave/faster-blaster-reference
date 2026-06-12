/* Tests for dlancb_ */
#include "../test_common.h"

extern double dlancb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);

static void test_dlancb_basic(void) {
    TEST_SUITE("dlancb_ basic");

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
        double ab[9] = {1.0, -2.0, 3.0, -4.0, 5.0, -6.0, 7.0, -8.0, 9.0};
        double work[3] = {10.0, 11.0, 12.0};

        ASSERT_EQ_DBL(dlancb_(&max_norm, &n, &kl, &ku, ab, &ldab, work), 8.0, 1.0e-12, "dlancb M norm");
        ASSERT_EQ_DBL(dlancb_(&one_norm, &n, &kl, &ku, ab, &ldab, work), 15.0, 1.0e-12, "dlancb O norm");
        ASSERT_EQ_DBL(dlancb_(&inf_norm, &n, &kl, &ku, ab, &ldab, work), 15.0, 1.0e-12, "dlancb I norm");
        ASSERT_EQ_DBL(dlancb_(&frob_norm, &n, &kl, &ku, ab, &ldab, work), sqrt(203.0), 1.0e-12, "dlancb F norm");
        ASSERT_EQ_DBL(ab[0], 1.0, 0.0, "ab[0] unchanged");
        ASSERT_EQ_DBL(ab[8], 9.0, 0.0, "ab[8] unchanged");
        ASSERT_EQ_DBL(work[0], 10.0, 0.0, "work[0] unchanged");
        ASSERT_EQ_DBL(work[2], 12.0, 0.0, "work[2] unchanged");
    }

    TEST_CASE("zero size returns zero and leaves buffers unchanged");
    {
        char norm = 'M';
        int n = 0;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double ab[1] = {5.0};
        double work[1] = {6.0};

        ASSERT_EQ_DBL(dlancb_(&norm, &n, &kl, &ku, ab, &ldab, work), 0.0, 0.0, "zero-size norm");

        ASSERT_EQ_DBL(ab[0], 5.0, 0.0, "zero-size ab unchanged");
        ASSERT_EQ_DBL(work[0], 6.0, 0.0, "zero-size work unchanged");
    }
}

int main(void) {
    test_dlancb_basic();
    print_test_summary("dlancb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
