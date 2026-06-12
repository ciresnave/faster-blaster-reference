/* Test for dlannb_ */
#include "../test_common.h"

extern double dlannb_(char *norm, int *n, int *k, double *ab, int *ldab, double *work);

static void test_dlannb_basic(void) {
    TEST_SUITE("dlannb_ basic");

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
        double ab[6] = {1.0, -2.0, 3.0, -4.0, 5.0, -6.0};
        double work[3] = {7.0, 8.0, 9.0};
        double work_one[3] = {0.0, 0.0, 0.0};
        double work_inf[3] = {0.0, 0.0, 0.0};

        ASSERT_EQ_DBL(dlannb_(&max_norm, &n, &k, ab, &ldab, work), 5.0, 1.0e-12, "dlannb active-band max norm");
        ASSERT_EQ_DBL(dlannb_(&one_norm, &n, &k, ab, &ldab, work_one), 9.0, 1.0e-12, "dlannb one norm");
        ASSERT_EQ_DBL(dlannb_(&inf_norm, &n, &k, ab, &ldab, work_inf), 9.0, 1.0e-12, "dlannb infinity norm");
        ASSERT_EQ_DBL(dlannb_(&frob_norm, &n, &k, ab, &ldab, work), sqrt(75.0), 1.0e-12, "dlannb Frobenius norm");
        ASSERT_EQ_DBL(dlannb_(&frob_alias, &n, &k, ab, &ldab, work), sqrt(75.0), 1.0e-12, "dlannb E norm alias");

        ASSERT_EQ_DBL(ab[0], 1.0, 0.0, "ab[0] unchanged");
        ASSERT_EQ_DBL(ab[5], -6.0, 0.0, "ab[5] unchanged");
        ASSERT_EQ_DBL(work[0], 7.0, 0.0, "work[0] unchanged");
        ASSERT_EQ_DBL(work[2], 9.0, 0.0, "work[2] unchanged");
    }

    TEST_CASE("zero size returns zero and leaves the buffers unchanged");
    {
        char norm = 'M';
        int n = 0;
        int k = 0;
        int ldab = 1;
        double ab[1] = {5.0};
        double work[1] = {6.0};

        ASSERT_EQ_DBL(dlannb_(&norm, &n, &k, ab, &ldab, work), 0.0, 0.0, "dlannb zero size");

        ASSERT_EQ_DBL(ab[0], 5.0, 0.0, "zero-size ab unchanged");
        ASSERT_EQ_DBL(work[0], 6.0, 0.0, "zero-size work unchanged");
    }
}

int main(void) {
    test_dlannb_basic();
    print_test_summary("dlannb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
