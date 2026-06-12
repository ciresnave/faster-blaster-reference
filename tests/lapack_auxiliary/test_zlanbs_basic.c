/* Deterministic tests for zlanbs_. */
#include "../test_common.h"

extern double zlanbs_(const char *norm, const int *m, const int *n, const int *kl, const int *ku, const double *ab,
                      const int *ldab, double *work);

static void test_zlanbs_basic(void) {
    TEST_SUITE("zlanbs_ basic");

    TEST_CASE("diagonal-band storage returns the current M O and F norms");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char frob_norm = 'F';
        int m = 2;
        int n = 2;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double work[2] = {9.0, 8.0};
        double ab[4] = {3.0, 4.0, 0.0, 2.0};

        ASSERT_EQ_DBL(zlanbs_(&max_norm, &m, &n, &kl, &ku, ab, &ldab, work), 5.0, 1.0e-12, "zlanbs_ M norm");
        ASSERT_EQ_DBL(zlanbs_(&one_norm, &m, &n, &kl, &ku, ab, &ldab, work), 5.0, 1.0e-12, "zlanbs_ O norm");
        ASSERT_EQ_DBL(zlanbs_(&frob_norm, &m, &n, &kl, &ku, ab, &ldab, work), sqrt(29.0), 1.0e-12, "zlanbs_ F norm");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "work[0] unchanged");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "work[1] unchanged");
    }

    TEST_CASE("null storage and non-positive dimensions return zero");
    {
        char norm = 'M';
        int m = 2;
        int n = 2;
        int kl = 0;
        int ku = 0;
        int ldab = 1;
        double work[2] = {0.0, 0.0};
        double ab[2] = {7.0, 6.0};
        int zero = 0;

        ASSERT_EQ_DBL(zlanbs_(&norm, &m, &n, &kl, &ku, NULL, &ldab, work), 0.0, 0.0, "zlanbs_ null ab");
        ASSERT_EQ_DBL(zlanbs_(&norm, &zero, &n, &kl, &ku, ab, &ldab, work), 0.0, 0.0, "zlanbs_ zero m");
        ASSERT_EQ_DBL(zlanbs_(&norm, &m, &zero, &kl, &ku, ab, &ldab, work), 0.0, 0.0, "zlanbs_ zero n");
    }
}

int main(void) {
    srand(42);
    test_zlanbs_basic();
    print_test_summary("zlanbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}