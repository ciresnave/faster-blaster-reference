/* Additional deterministic tests for zlangb_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern double zlangb_(char *norm, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *rwork);

static void test_zlangb_active_subset_one_norm_nonunit_padded_band_layout(void) {
    TEST_SUITE("zlangb_ v2");

    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the one norm");
    {
        char norm = '1';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double _Complex ab[15] = {ZC(81.0, 0.0), ZC(3.0, 4.0), ZC(-1.0, 0.0), ZC(82.0, 0.0), ZC(83.0, 0.0),
                                  ZC(0.0, 2.0), ZC(6.0, 8.0), ZC(4.0, 0.0), ZC(84.0, 0.0), ZC(85.0, 0.0),
                                  ZC(0.0, 5.0), ZC(8.0, 15.0), ZC(86.0, 0.0), ZC(87.0, 0.0), ZC(88.0, 0.0)};
        double rwork[5] = {91.0, 92.0, 93.0, 94.0, 95.0};

        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 22.0, 1.0e-12,
                      "zlangb_ computes the active subset one norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(creal(ab[0]), 81.0, 1.0e-12,
                      "zlangb_ preserves the leading padded complex band sentinel");
        ASSERT_EQ_DBL(creal(ab[14]), 88.0, 1.0e-12,
                      "zlangb_ preserves the trailing padded complex band sentinel");
    }
}

static void test_zlangb_active_subset_infinity_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the infinity norm");
    {
        char norm = 'i';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double _Complex ab[15] = {ZC(101.0, 0.0), ZC(3.0, 4.0), ZC(-1.0, 0.0), ZC(102.0, 0.0), ZC(103.0, 0.0),
                                  ZC(0.0, 2.0), ZC(6.0, 8.0), ZC(4.0, 0.0), ZC(104.0, 0.0), ZC(105.0, 0.0),
                                  ZC(0.0, 5.0), ZC(8.0, 15.0), ZC(106.0, 0.0), ZC(107.0, 0.0), ZC(108.0, 0.0)};
        double rwork[5] = {111.0, 112.0, 113.0, 114.0, 115.0};

        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 21.0, 1.0e-12,
                      "zlangb_ computes the active subset infinity norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(creal(ab[3]), 102.0, 1.0e-12,
                      "zlangb_ preserves the upper padded complex band sentinel");
        ASSERT_EQ_DBL(rwork[4], 115.0, 1.0e-12,
                      "zlangb_ preserves the trailing complex work padding");
    }
}

static void test_zlangb_detects_invalid_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit padded band layout by returning zero");
    {
        char norm = 'Q';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double _Complex ab[15] = {ZC(121.0, 0.0), ZC(3.0, 4.0), ZC(-1.0, 0.0), ZC(122.0, 0.0), ZC(123.0, 0.0),
                                  ZC(0.0, 2.0), ZC(6.0, 8.0), ZC(4.0, 0.0), ZC(124.0, 0.0), ZC(125.0, 0.0),
                                  ZC(0.0, 5.0), ZC(8.0, 15.0), ZC(126.0, 0.0), ZC(127.0, 0.0), ZC(128.0, 0.0)};
        double rwork[5] = {131.0, 132.0, 133.0, 134.0, 135.0};

        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12,
                      "zlangb_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(creal(ab[8]), 124.0, 1.0e-12,
                      "zlangb_ preserves invalid-norm padded complex band storage");
        ASSERT_EQ_DBL(rwork[0], 131.0, 1.0e-12,
                      "zlangb_ preserves the invalid-norm complex work buffer start");
    }
}

static void test_zlangb_boundary_singleton_nonunit_padded_band_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit padded band layout honors a lowercase selector and ignores trailing band padding");
    {
        char norm = 'm';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 3;
        double _Complex ab_storage[5] = {ZC(141.0, 0.0), ZC(3.0, 4.0), ZC(142.0, 0.0), ZC(143.0, 0.0),
                                         ZC(144.0, 0.0)};
        double _Complex *ab = ab_storage + 1;
        double rwork[3] = {151.0, 152.0, 153.0};

        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 5.0, 1.0e-12,
                      "zlangb_ uses only the singleton active entry in the non-unit padded band layout");
        ASSERT_EQ_DBL(creal(ab_storage[0]), 141.0, 1.0e-12,
                      "zlangb_ preserves the singleton leading complex sentinel");
        ASSERT_EQ_DBL(creal(ab_storage[3]), 143.0, 1.0e-12,
                      "zlangb_ preserves the singleton trailing band padding");
    }
}

static void test_zlangb_active_subset_frobenius_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the Frobenius norm");
    {
        char norm = 'F';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double _Complex ab[15] = {ZC(161.0, 0.0), ZC(3.0, 4.0), ZC(-1.0, 0.0), ZC(162.0, 0.0), ZC(163.0, 0.0),
                                  ZC(0.0, 2.0), ZC(6.0, 8.0), ZC(4.0, 0.0), ZC(164.0, 0.0), ZC(165.0, 0.0),
                                  ZC(0.0, 5.0), ZC(8.0, 15.0), ZC(166.0, 0.0), ZC(167.0, 0.0), ZC(168.0, 0.0)};
        double rwork[5] = {171.0, 172.0, 173.0, 174.0, 175.0};

        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, sqrt(460.0), 1.0e-12,
                      "zlangb_ computes the active subset Frobenius norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(creal(ab[9]), 165.0, 1.0e-12,
                      "zlangb_ preserves Frobenius padded complex storage beyond the active subset");
        ASSERT_EQ_DBL(rwork[4], 175.0, 1.0e-12,
                      "zlangb_ preserves the Frobenius complex work buffer tail");
    }
}

static void test_zlangb_active_subset_max_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the max norm");
    {
        char norm = 'M';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double _Complex ab[15] = {ZC(181.0, 0.0), ZC(3.0, 4.0), ZC(-1.0, 0.0), ZC(182.0, 0.0), ZC(183.0, 0.0),
                                  ZC(0.0, 2.0), ZC(6.0, 8.0), ZC(4.0, 0.0), ZC(184.0, 0.0), ZC(185.0, 0.0),
                                  ZC(0.0, 5.0), ZC(8.0, 15.0), ZC(186.0, 0.0), ZC(187.0, 0.0), ZC(188.0, 0.0)};
        double rwork[5] = {191.0, 192.0, 193.0, 194.0, 195.0};

        double value = zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 17.0, 1.0e-12,
                      "zlangb_ computes the active subset max norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(creal(ab[4]), 183.0, 1.0e-12,
                      "zlangb_ preserves max-norm padded complex storage above the active subset");
        ASSERT_EQ_DBL(rwork[2], 193.0, 1.0e-12,
                      "zlangb_ preserves the max-norm complex work buffer interior padding");
    }
}

int main(void) {
    test_zlangb_active_subset_one_norm_nonunit_padded_band_layout();
    test_zlangb_active_subset_infinity_norm_nonunit_padded_band_layout();
    test_zlangb_detects_invalid_norm_nonunit_padded_band_layout();
    test_zlangb_boundary_singleton_nonunit_padded_band_layout();
    test_zlangb_active_subset_frobenius_norm_nonunit_padded_band_layout();
    test_zlangb_active_subset_max_norm_nonunit_padded_band_layout();
    print_test_summary("zlangb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}