/* Additional deterministic tests for zlanhs_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work);

static void test_zlanhs_upper_hessenberg_subset_one_norm(void) {
    TEST_SUITE("zlanhs_ v2");

    TEST_CASE("Upper Hessenberg active subset in non-unit leading dimension layout uses only active entries for the "
              "one norm");
    {
        char norm = 'O';
        int n = 4;
        int lda = 6;
        double _Complex a[24] = {ZC(1.0, 0.0),   ZC(2.0, 0.0),   ZC(900.0, 0.0), ZC(901.0, 0.0), ZC(902.0, 0.0),
                                 ZC(903.0, 0.0), ZC(3.0, 0.0),   ZC(4.0, 0.0),   ZC(5.0, 0.0),   ZC(904.0, 0.0),
                                 ZC(905.0, 0.0), ZC(906.0, 0.0), ZC(6.0, 0.0),   ZC(7.0, 0.0),   ZC(8.0, 0.0),
                                 ZC(9.0, 0.0),   ZC(907.0, 0.0), ZC(908.0, 0.0), ZC(10.0, 0.0),  ZC(11.0, 0.0),
                                 ZC(12.0, 0.0),  ZC(13.0, 0.0),  ZC(909.0, 0.0), ZC(910.0, 0.0)};
        double work[6] = {101.0, 102.0, 103.0, 104.0, 105.0, 106.0};

        double value = zlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 46.0, 1.0e-12, "zlanhs_ computes the one norm from only the active Hessenberg subset");
        ASSERT_EQ_DBL(work[0], 101.0, 1.0e-12,
                      "zlanhs_ preserves the work buffer for a non-infinity norm at the start");
        ASSERT_EQ_DBL(work[5], 106.0, 1.0e-12, "zlanhs_ preserves the work buffer for a non-infinity norm at the end");
    }
}

static void test_zlanhs_upper_hessenberg_subset_infinity_norm(void) {
    TEST_CASE("Upper Hessenberg active subset in non-unit leading dimension layout uses only active entries for the "
              "infinity norm");
    {
        char norm = 'i';
        int n = 4;
        int lda = 6;
        double _Complex a[24] = {ZC(1.0, 0.0),   ZC(2.0, 0.0),   ZC(900.0, 0.0), ZC(901.0, 0.0), ZC(902.0, 0.0),
                                 ZC(903.0, 0.0), ZC(3.0, 0.0),   ZC(4.0, 0.0),   ZC(5.0, 0.0),   ZC(904.0, 0.0),
                                 ZC(905.0, 0.0), ZC(906.0, 0.0), ZC(6.0, 0.0),   ZC(7.0, 0.0),   ZC(8.0, 0.0),
                                 ZC(9.0, 0.0),   ZC(907.0, 0.0), ZC(908.0, 0.0), ZC(10.0, 0.0),  ZC(11.0, 0.0),
                                 ZC(12.0, 0.0),  ZC(13.0, 0.0),  ZC(909.0, 0.0), ZC(910.0, 0.0)};
        double work[6] = {201.0, 202.0, 203.0, 204.0, 205.0, 206.0};

        double value = zlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 25.0, 1.0e-12, "zlanhs_ computes the infinity norm from the active Hessenberg subset");
        ASSERT_EQ_DBL(work[0], 20.0, 1.0e-12, "zlanhs_ resets and accumulates the first row sum for the infinity norm");
        ASSERT_EQ_DBL(work[3], 22.0, 1.0e-12, "zlanhs_ accumulates the final active row sum for the infinity norm");
        ASSERT_EQ_DBL(work[5], 206.0, 1.0e-12, "zlanhs_ leaves padding beyond n unchanged in the work buffer");
    }
}

static void test_zlanhs_detects_invalid_norm_frobenius_fallback(void) {
    TEST_CASE(
        "Detects an invalid norm selector in non-unit leading dimension layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        int n = 4;
        int lda = 6;
        double _Complex a[24] = {ZC(1.0, 0.0),   ZC(2.0, 0.0),   ZC(900.0, 0.0), ZC(901.0, 0.0), ZC(902.0, 0.0),
                                 ZC(903.0, 0.0), ZC(3.0, 0.0),   ZC(4.0, 0.0),   ZC(5.0, 0.0),   ZC(904.0, 0.0),
                                 ZC(905.0, 0.0), ZC(906.0, 0.0), ZC(6.0, 0.0),   ZC(7.0, 0.0),   ZC(8.0, 0.0),
                                 ZC(9.0, 0.0),   ZC(907.0, 0.0), ZC(908.0, 0.0), ZC(10.0, 0.0),  ZC(11.0, 0.0),
                                 ZC(12.0, 0.0),  ZC(13.0, 0.0),  ZC(909.0, 0.0), ZC(910.0, 0.0)};
        double work[6] = {301.0, 302.0, 303.0, 304.0, 305.0, 306.0};

        double value = zlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, sqrt(819.0), 1.0e-12, "zlanhs_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 301.0, 1.0e-12,
                      "zlanhs_ preserves the work buffer after an invalid non-infinity norm at the start");
        ASSERT_EQ_DBL(work[5], 306.0, 1.0e-12,
                      "zlanhs_ preserves the work buffer after an invalid non-infinity norm at the end");
    }
}

static void test_zlanhs_lowercase_max_selector_stride_layout(void) {
    TEST_CASE("Lowercase max selector in non-unit leading dimension layout ignores below-subdiagonal sentinels");
    {
        char norm = 'm';
        int n = 4;
        int lda = 6;
        double _Complex a[24] = {ZC(1.0, 0.0),   ZC(2.0, 0.0),   ZC(900.0, 0.0), ZC(901.0, 0.0), ZC(902.0, 0.0),
                                 ZC(903.0, 0.0), ZC(3.0, 0.0),   ZC(4.0, 0.0),   ZC(5.0, 0.0),   ZC(904.0, 0.0),
                                 ZC(905.0, 0.0), ZC(906.0, 0.0), ZC(6.0, 0.0),   ZC(7.0, 0.0),   ZC(8.0, 0.0),
                                 ZC(9.0, 0.0),   ZC(907.0, 0.0), ZC(908.0, 0.0), ZC(10.0, 0.0),  ZC(11.0, 0.0),
                                 ZC(12.0, 0.0),  ZC(13.0, 0.0),  ZC(909.0, 0.0), ZC(910.0, 0.0)};
        double work[6] = {401.0, 402.0, 403.0, 404.0, 405.0, 406.0};

        double value = zlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 13.0, 1.0e-12, "zlanhs_ ignores below-subdiagonal sentinels for the max norm");
        ASSERT_EQ_DBL(work[0], 401.0, 1.0e-12, "zlanhs_ preserves the lowercase max-norm work buffer at the start");
        ASSERT_EQ_DBL(work[5], 406.0, 1.0e-12, "zlanhs_ preserves the lowercase max-norm work buffer at the end");
    }
}

static void test_zlanhs_signed_active_subset_one_norm(void) {
    TEST_CASE(
        "One norm in non-unit leading dimension layout uses absolute values from a signed active Hessenberg subset");
    {
        char norm = 'o';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(-2.0, 0.0), ZC(5.0, 0.0),  ZC(700.0, 0.0), ZC(701.0, 0.0), ZC(702.0, 0.0),
                                 ZC(3.0, 0.0),  ZC(-6.0, 0.0), ZC(8.0, 0.0),   ZC(703.0, 0.0), ZC(704.0, 0.0),
                                 ZC(-4.0, 0.0), ZC(7.0, 0.0),  ZC(-9.0, 0.0),  ZC(705.0, 0.0), ZC(706.0, 0.0)};
        double work[5] = {501.0, 502.0, 503.0, 504.0, 505.0};

        double value = zlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 20.0, 1.0e-12, "zlanhs_ uses absolute values from the signed active Hessenberg subset");
        ASSERT_EQ_DBL(work[0], 501.0, 1.0e-12, "zlanhs_ preserves the signed-subset work buffer at the start");
        ASSERT_EQ_DBL(work[4], 505.0, 1.0e-12, "zlanhs_ preserves the signed-subset work buffer at the end");
    }
}

int main(void) {
    test_zlanhs_upper_hessenberg_subset_one_norm();
    test_zlanhs_upper_hessenberg_subset_infinity_norm();
    test_zlanhs_detects_invalid_norm_frobenius_fallback();
    test_zlanhs_lowercase_max_selector_stride_layout();
    test_zlanhs_signed_active_subset_one_norm();
    print_test_summary("zlanhs_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}