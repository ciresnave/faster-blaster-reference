/* Test for zlancb_ */
#include "../test_common.h"
#include <stdlib.h>

extern double zlancb_(const char *norm, const int *m, const int *n, const int *k, const double *ab, const int *ldab,
                      double *work);

static void test_zlancb_basic(void) {
    TEST_SUITE("zlancb_ basic");

    TEST_CASE("returns the current M O I and F norms for stored complex band data");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        int m = 2;
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {9.0, 8.0};
        double ab[8] = {
            3.0, 4.0,
            0.0, 0.0,
            1.0, 0.0,
            0.0, 2.0
        };

        ASSERT_EQ_DBL(zlancb_(&max_norm, &m, &n, &k, ab, &ldab, work), 5.0, 1.0e-12, "zlancb_ M norm");
        ASSERT_EQ_DBL(zlancb_(&one_norm, &m, &n, &k, ab, &ldab, work), 5.0, 1.0e-12, "zlancb_ O norm");
        ASSERT_EQ_DBL(zlancb_(&inf_norm, &m, &n, &k, ab, &ldab, work), 5.0, 1.0e-12, "zlancb_ I norm");
        ASSERT_EQ_DBL(zlancb_(&frob_norm, &m, &n, &k, ab, &ldab, work), sqrt(30.0), 1.0e-12, "zlancb_ F norm");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "work[0] unchanged");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "work[1] unchanged");
    }

    TEST_CASE("null storage or non-positive dimensions return zero");
    {
        char norm = 'M';
        int m = 2;
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {0.0, 0.0};
        double ab[8] = {0.0};
        int zero = 0;

        ASSERT_EQ_DBL(zlancb_(&norm, &m, &n, &k, NULL, &ldab, work), 0.0, 0.0, "null ab");
        ASSERT_EQ_DBL(zlancb_(&norm, &zero, &n, &k, ab, &ldab, work), 0.0, 0.0, "zero m");
        ASSERT_EQ_DBL(zlancb_(&norm, &m, &zero, &k, ab, &ldab, work), 0.0, 0.0, "zero n");
    }
}

int main(void) {
    srand(42);
    test_zlancb_basic();
    print_test_summary("zlancb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
