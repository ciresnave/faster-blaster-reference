/* Test for zlannb_ */
#include "../test_common.h"
#include <stdlib.h>

extern double zlannb_(const char *norm, const int *n, const int *k, const double _Complex *ab, const int *ldab,
                      const double *work);

static double _Complex fb_test_zlannb_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_zlannb_basic(void) {
    TEST_SUITE("zlannb_ basic");

    TEST_CASE("returns the maximum element magnitude for norm M");
    {
        char norm = 'M';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {9.0, 8.0};
        double _Complex ab[4] = {
            fb_test_zlannb_make(3.0, 4.0),
            fb_test_zlannb_make(0.0, 0.0),
            fb_test_zlannb_make(1.0, 0.0),
            fb_test_zlannb_make(0.0, 2.0)
        };

        double value = zlannb_(&norm, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12, "zlannb_ M norm");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "work[0] unchanged");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "work[1] unchanged");
        ASSERT_EQ_DBL(__real__(ab[0]), 3.0, 0.0, "ab[0] real unchanged");
        ASSERT_EQ_DBL(__imag__(ab[0]), 4.0, 0.0, "ab[0] imag unchanged");
    }

    TEST_CASE("returns the maximum column sum for norms O and I, and Frobenius for F and E");
    {
        char one_norm = 'O';
        char inf_norm = 'I';
        char frob_norm = 'F';
        char frob_alias = 'E';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {0.0, 0.0};
        double _Complex ab[4] = {
            fb_test_zlannb_make(3.0, 4.0),
            fb_test_zlannb_make(0.0, 0.0),
            fb_test_zlannb_make(1.0, 0.0),
            fb_test_zlannb_make(0.0, 2.0)
        };

        double one_value = zlannb_(&one_norm, &n, &k, ab, &ldab, work);
        double inf_value = zlannb_(&inf_norm, &n, &k, ab, &ldab, work);
        double frob_value = zlannb_(&frob_norm, &n, &k, ab, &ldab, work);
        double frob_alias_value = zlannb_(&frob_alias, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(one_value, 5.0, 1.0e-12, "zlannb_ O norm");
        ASSERT_EQ_DBL(inf_value, 5.0, 1.0e-12, "zlannb_ I norm");
        ASSERT_EQ_DBL(frob_value, sqrt(30.0), 1.0e-12, "zlannb_ F norm");
        ASSERT_EQ_DBL(frob_alias_value, sqrt(30.0), 1.0e-12, "zlannb_ E norm");
    }

    TEST_CASE("null required inputs return zero");
    {
        char norm = 'M';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double work[2] = {0.0, 0.0};
        double _Complex ab[4] = {0.0};

        ASSERT_EQ_DBL(zlannb_(NULL, &n, &k, ab, &ldab, work), 0.0, 0.0, "null norm");
        ASSERT_EQ_DBL(zlannb_(&norm, NULL, &k, ab, &ldab, work), 0.0, 0.0, "null n");
        ASSERT_EQ_DBL(zlannb_(&norm, &n, NULL, ab, &ldab, work), 0.0, 0.0, "null k");
        ASSERT_EQ_DBL(zlannb_(&norm, &n, &k, NULL, &ldab, work), 0.0, 0.0, "null ab");
        ASSERT_EQ_DBL(zlannb_(&norm, &n, &k, ab, NULL, work), 0.0, 0.0, "null ldab");
    }
}

int main(void) {
    srand(42);
    test_zlannb_basic();
    print_test_summary("zlannb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}


