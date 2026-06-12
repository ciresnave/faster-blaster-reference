/* Additional deterministic tests for zlantp_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern double zlantp_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rwork);

static void test_zlantp_upper_subset_packed_layout(void) {
    TEST_SUITE("zlantp_ v2");

    TEST_CASE("Upper active subset in packed layout uses only active entries for the one norm");
    {
        char norm = 'o';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double rwork[5] = {101.0, 102.0, 103.0, 104.0, 105.0};

        double value = zlantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_DBL(value, 15.0, 1.0e-12, "zlantp_ computes the upper active subset one norm");
        ASSERT_EQ_DBL(rwork[0], 101.0, 1.0e-12, "zlantp_ preserves the packed layout work buffer start");
        ASSERT_EQ_DBL(rwork[4], 105.0, 1.0e-12, "zlantp_ preserves the packed layout work buffer end");
    }
}

static void test_zlantp_lower_subset_packed_layout(void) {
    TEST_CASE("Lower active subset in packed layout uses only active entries for the infinity norm");
    {
        char norm = 'i';
        char uplo = 'L';
        char diag = 'N';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(4.0, 0.0), ZC(3.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double rwork[5] = {111.0, 112.0, 113.0, 114.0, 115.0};

        double value = zlantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_DBL(value, 15.0, 1.0e-12, "zlantp_ computes the lower active subset infinity norm");
        ASSERT_EQ_DBL(rwork[0], 111.0, 1.0e-12, "zlantp_ preserves the lower packed layout work buffer start");
        ASSERT_EQ_DBL(rwork[4], 115.0, 1.0e-12, "zlantp_ preserves the lower packed layout work buffer end");
    }
}

static void test_zlantp_detects_invalid_norm_packed_layout(void) {
    TEST_CASE("Detects an invalid norm selector in packed layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double rwork[5] = {121.0, 122.0, 123.0, 124.0, 125.0};

        double value = zlantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_DBL(value, sqrt(91.0), 1.0e-12, "zlantp_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(rwork[0], 121.0, 1.0e-12, "zlantp_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(rwork[4], 125.0, 1.0e-12, "zlantp_ preserves the invalid norm work buffer end");
    }
}

static void test_zlantp_detects_invalid_uplo_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in packed layout by using the lower active subset");
    {
        char norm = 'I';
        char uplo = 'X';
        char diag = 'N';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(4.0, 0.0), ZC(3.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double rwork[5] = {131.0, 132.0, 133.0, 134.0, 135.0};

        double value = zlantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_DBL(value, 15.0, 1.0e-12,
                      "zlantp_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_DBL(rwork[0], 131.0, 1.0e-12, "zlantp_ preserves the invalid uplo work buffer start");
        ASSERT_EQ_DBL(rwork[4], 135.0, 1.0e-12, "zlantp_ preserves the invalid uplo work buffer end");
    }
}

static void test_zlantp_detects_invalid_diag_packed_layout(void) {
    TEST_CASE("Detects an invalid diag selector in packed layout by treating the diagonal as non-unit");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'X';
        int n = 2;
        double _Complex ap[3] = {ZC(7.0, 0.0), ZC(1.0, 0.0), ZC(9.0, 0.0)};
        double rwork[4] = {141.0, 142.0, 143.0, 144.0};

        double value = zlantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12, "zlantp_ treats an invalid diag selector as non-unit");
        ASSERT_EQ_DBL(rwork[0], 141.0, 1.0e-12, "zlantp_ preserves the invalid diag work buffer start");
        ASSERT_EQ_DBL(rwork[3], 144.0, 1.0e-12, "zlantp_ preserves the invalid diag work buffer end");
    }
}

int main(void) {
    test_zlantp_upper_subset_packed_layout();
    test_zlantp_lower_subset_packed_layout();
    test_zlantp_detects_invalid_norm_packed_layout();
    test_zlantp_detects_invalid_uplo_packed_layout();
    test_zlantp_detects_invalid_diag_packed_layout();
    print_test_summary("zlantp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}