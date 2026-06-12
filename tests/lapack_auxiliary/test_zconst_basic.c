/* Test for zconst_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zconst_(int *m, int *n, double *alpha_re, double *alpha_im, double *a, int *lda);

static void test_zconst_basic(void) {
    TEST_SUITE("zconst_ basic");

    TEST_CASE("fills a rectangular complex matrix with the requested constant");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        double alpha_re = 1.5;
        double alpha_im = -0.5;
        double a[12] = {9.0, 9.0, 9.0, 9.0, 7.0, 7.0, 9.0, 9.0, 9.0, 9.0, 7.0, 7.0};

        zconst_(&m, &n, &alpha_re, &alpha_im, a, &lda);

        ASSERT_EQ_DBL(a[0], 1.5, 0.0, "a(0,0) real");
        ASSERT_EQ_DBL(a[1], -0.5, 0.0, "a(0,0) imag");
        ASSERT_EQ_DBL(a[2], 1.5, 0.0, "a(1,0) real");
        ASSERT_EQ_DBL(a[3], -0.5, 0.0, "a(1,0) imag");
        ASSERT_EQ_DBL(a[6], 1.5, 0.0, "a(0,1) real");
        ASSERT_EQ_DBL(a[7], -0.5, 0.0, "a(0,1) imag");
        ASSERT_EQ_DBL(a[8], 1.5, 0.0, "a(1,1) real");
        ASSERT_EQ_DBL(a[9], -0.5, 0.0, "a(1,1) imag");
        ASSERT_EQ_DBL(a[4], 7.0, 0.0, "guard row column 0 real");
        ASSERT_EQ_DBL(a[5], 7.0, 0.0, "guard row column 0 imag");
        ASSERT_EQ_DBL(a[10], 7.0, 0.0, "guard row column 1 real");
        ASSERT_EQ_DBL(a[11], 7.0, 0.0, "guard row column 1 imag");
    }

    TEST_CASE("zero dimensions leave the buffer unchanged");
    {
        int m = 0;
        int n = 2;
        int lda = 1;
        double alpha_re = 3.0;
        double alpha_im = 4.0;
        double a[2] = {8.0, 9.0};

        zconst_(&m, &n, &alpha_re, &alpha_im, a, &lda);

        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "quick return preserves real part");
        ASSERT_EQ_DBL(a[1], 9.0, 0.0, "quick return preserves imag part");
    }

    TEST_CASE("negative dimensions leave the buffer unchanged");
    {
        int m = -1;
        int n = 2;
        int lda = 2;
        double alpha_re = 3.0;
        double alpha_im = 4.0;
        double a[8] = {8.0, 9.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        zconst_(&m, &n, &alpha_re, &alpha_im, a, &lda);

        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "negative m preserves a[0] real");
        ASSERT_EQ_DBL(a[1], 9.0, 0.0, "negative m preserves a[0] imag");
        ASSERT_EQ_DBL(a[6], 5.0, 0.0, "negative m preserves tail real");
        ASSERT_EQ_DBL(a[7], 6.0, 0.0, "negative m preserves tail imag");
    }

    TEST_CASE("null required pointers trigger a no-op");
    {
        int m = 1;
        int n = 1;
        int lda = 1;
        double alpha_re = 7.0;
        double alpha_im = -3.0;
        double a[2] = {5.0, 6.0};

        zconst_(&m, &n, NULL, &alpha_im, a, &lda);
        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "null real alpha preserves real part");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "null real alpha preserves imag part");

        zconst_(&m, &n, &alpha_re, NULL, a, &lda);
        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "null imag alpha preserves real part");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "null imag alpha preserves imag part");

        zconst_(&m, &n, &alpha_re, &alpha_im, NULL, &lda);
        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "null matrix pointer leaves caller buffer intact real");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "null matrix pointer leaves caller buffer intact imag");
    }
}

int main(void) {
    srand(42);
    test_zconst_basic();
    print_test_summary("zconst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
