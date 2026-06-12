/* Deterministic tests for dlanbs_. */
#include "../test_common.h"

extern double dlanbs_(const char *norm, const char *uplo, const int *n, const int *k, const double *ab, const int *ldab,
                      double *work);

static void test_dlanbs_basic(void) {
    TEST_SUITE("dlanbs_ basic");

    TEST_CASE("lower storage returns the current M F and I norms");
    {
        char max_norm = 'M';
        char frob_norm = 'F';
        char inf_norm = 'I';
        char lower = 'L';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {9.0, 8.0};
        double ab[4] = {3.0, 4.0, 5.0, 0.0};

        ASSERT_EQ_DBL(dlanbs_(&max_norm, &lower, &n, &k, ab, &ldab, work), 5.0, 1.0e-12, "dlanbs_ M norm");
        ASSERT_EQ_DBL(dlanbs_(&frob_norm, &lower, &n, &k, ab, &ldab, work), sqrt(50.0), 1.0e-12, "dlanbs_ F norm");
        ASSERT_EQ_DBL(dlanbs_(&inf_norm, &lower, &n, &k, ab, &ldab, work), 9.0, 1.0e-12, "dlanbs_ I norm");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "work[0] unchanged");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "work[1] unchanged");
    }

    TEST_CASE("upper storage max norm uses the upper-band branch");
    {
        char max_norm = 'M';
        char upper = 'U';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {0.0, 0.0};
        double ab[4] = {99.0, 3.0, 4.0, 5.0};

        ASSERT_EQ_DBL(dlanbs_(&max_norm, &upper, &n, &k, ab, &ldab, work), 5.0, 1.0e-12, "dlanbs_ upper-band M norm");
    }

    TEST_CASE("zero size returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int k = 1;
        int ldab = 2;
        double work[1] = {0.0};
        double ab[2] = {7.0, 6.0};

        ASSERT_EQ_DBL(dlanbs_(&norm, &uplo, &n, &k, ab, &ldab, work), 0.0, 0.0, "dlanbs_ zero size");
    }
}

int main(void) {
    srand(42);
    test_dlanbs_basic();
    print_test_summary("dlanbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}