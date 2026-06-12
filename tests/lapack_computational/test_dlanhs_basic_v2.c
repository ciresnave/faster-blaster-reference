/* Additional deterministic tests for dlanhs_. */
#include "../test_common.h"
#include <math.h>

extern double dlanhs_(const char *norm, int *n, double *a, int *lda, double *work);

static void test_dlanhs_upper_hessenberg_subset_one_norm(void) {
    TEST_SUITE("dlanhs_ v2");

    TEST_CASE("Upper Hessenberg active subset in non-unit leading dimension layout uses only active entries for the "
              "one norm");
    {
        char norm = 'O';
        int n = 4;
        int lda = 6;
        double a[24] = {1.0, 2.0, 900.0, 901.0, 902.0, 903.0, 3.0,  4.0,  5.0,  904.0, 905.0, 906.0,
                        6.0, 7.0, 8.0,   9.0,   907.0, 908.0, 10.0, 11.0, 12.0, 13.0,  909.0, 910.0};
        double work[6] = {101.0, 102.0, 103.0, 104.0, 105.0, 106.0};

        double value = dlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 46.0, 1.0e-12, "dlanhs_ computes the one norm from only the active Hessenberg subset");
        ASSERT_EQ_DBL(work[0], 101.0, 1.0e-12,
                      "dlanhs_ preserves the work buffer for a non-infinity norm at the start");
        ASSERT_EQ_DBL(work[5], 106.0, 1.0e-12, "dlanhs_ preserves the work buffer for a non-infinity norm at the end");
    }
}

static void test_dlanhs_upper_hessenberg_subset_infinity_norm(void) {
    TEST_CASE("Upper Hessenberg active subset in non-unit leading dimension layout uses only active entries for the "
              "infinity norm");
    {
        char norm = 'i';
        int n = 4;
        int lda = 6;
        double a[24] = {1.0, 2.0, 900.0, 901.0, 902.0, 903.0, 3.0,  4.0,  5.0,  904.0, 905.0, 906.0,
                        6.0, 7.0, 8.0,   9.0,   907.0, 908.0, 10.0, 11.0, 12.0, 13.0,  909.0, 910.0};
        double work[6] = {201.0, 202.0, 203.0, 204.0, 205.0, 206.0};

        double value = dlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 25.0, 1.0e-12, "dlanhs_ computes the infinity norm from the active Hessenberg subset");
        ASSERT_EQ_DBL(work[0], 20.0, 1.0e-12, "dlanhs_ resets and accumulates the first row sum for the infinity norm");
        ASSERT_EQ_DBL(work[3], 22.0, 1.0e-12, "dlanhs_ accumulates the final active row sum for the infinity norm");
        ASSERT_EQ_DBL(work[5], 206.0, 1.0e-12, "dlanhs_ leaves padding beyond n unchanged in the work buffer");
    }
}

static void test_dlanhs_detects_invalid_norm_frobenius_fallback(void) {
    TEST_CASE(
        "Detects an invalid norm selector in non-unit leading dimension layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        int n = 4;
        int lda = 6;
        double a[24] = {1.0, 2.0, 900.0, 901.0, 902.0, 903.0, 3.0,  4.0,  5.0,  904.0, 905.0, 906.0,
                        6.0, 7.0, 8.0,   9.0,   907.0, 908.0, 10.0, 11.0, 12.0, 13.0,  909.0, 910.0};
        double work[6] = {301.0, 302.0, 303.0, 304.0, 305.0, 306.0};

        double value = dlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, sqrt(819.0), 1.0e-12, "dlanhs_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 301.0, 1.0e-12,
                      "dlanhs_ preserves the work buffer after an invalid non-infinity norm at the start");
        ASSERT_EQ_DBL(work[5], 306.0, 1.0e-12,
                      "dlanhs_ preserves the work buffer after an invalid non-infinity norm at the end");
    }
}

static void test_dlanhs_lowercase_max_selector_stride_layout(void) {
    TEST_CASE("Lowercase max selector in non-unit leading dimension layout ignores below-subdiagonal sentinels");
    {
        char norm = 'm';
        int n = 4;
        int lda = 6;
        double a[24] = {1.0, 2.0, 900.0, 901.0, 902.0, 903.0, 3.0,  4.0,  5.0,  904.0, 905.0, 906.0,
                        6.0, 7.0, 8.0,   9.0,   907.0, 908.0, 10.0, 11.0, 12.0, 13.0,  909.0, 910.0};
        double work[6] = {401.0, 402.0, 403.0, 404.0, 405.0, 406.0};

        double value = dlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 13.0, 1.0e-12, "dlanhs_ ignores below-subdiagonal sentinels for the max norm");
        ASSERT_EQ_DBL(work[0], 401.0, 1.0e-12, "dlanhs_ preserves the lowercase max-norm work buffer at the start");
        ASSERT_EQ_DBL(work[5], 406.0, 1.0e-12, "dlanhs_ preserves the lowercase max-norm work buffer at the end");
    }
}

static void test_dlanhs_signed_active_subset_one_norm(void) {
    TEST_CASE(
        "One norm in non-unit leading dimension layout uses absolute values from a signed active Hessenberg subset");
    {
        char norm = 'o';
        int n = 3;
        int lda = 5;
        double a[15] = {-2.0, 5.0, 700.0, 701.0, 702.0, 3.0, -6.0, 8.0, 703.0, 704.0, -4.0, 7.0, -9.0, 705.0, 706.0};
        double work[5] = {501.0, 502.0, 503.0, 504.0, 505.0};

        double value = dlanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 20.0, 1.0e-12, "dlanhs_ uses absolute values from the signed active Hessenberg subset");
        ASSERT_EQ_DBL(work[0], 501.0, 1.0e-12, "dlanhs_ preserves the signed-subset work buffer at the start");
        ASSERT_EQ_DBL(work[4], 505.0, 1.0e-12, "dlanhs_ preserves the signed-subset work buffer at the end");
    }
}

int main(void) {
    test_dlanhs_upper_hessenberg_subset_one_norm();
    test_dlanhs_upper_hessenberg_subset_infinity_norm();
    test_dlanhs_detects_invalid_norm_frobenius_fallback();
    test_dlanhs_lowercase_max_selector_stride_layout();
    test_dlanhs_signed_active_subset_one_norm();
    print_test_summary("dlanhs_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}