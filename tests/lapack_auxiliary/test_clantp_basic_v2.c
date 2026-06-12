/* Additional deterministic tests for clantp_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern float clantp_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rwork);

static void test_clantp_upper_subset_packed_layout(void) {
    TEST_SUITE("clantp_ v2");

    TEST_CASE("Upper active subset in packed layout uses only active entries for the one norm");
    {
        char norm = 'o';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F),
                                FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float rwork[5] = {101.0F, 102.0F, 103.0F, 104.0F, 105.0F};

        float value = clantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_FLT(value, 15.0F, 1.0e-5F, "clantp_ computes the upper active subset one norm");
        ASSERT_EQ_FLT(rwork[0], 101.0F, 1.0e-5F, "clantp_ preserves the packed layout work buffer start");
        ASSERT_EQ_FLT(rwork[4], 105.0F, 1.0e-5F, "clantp_ preserves the packed layout work buffer end");
    }
}

static void test_clantp_lower_subset_packed_layout(void) {
    TEST_CASE("Lower active subset in packed layout uses only active entries for the infinity norm");
    {
        char norm = 'i';
        char uplo = 'L';
        char diag = 'N';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(4.0F, 0.0F),
                                FC(3.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float rwork[5] = {111.0F, 112.0F, 113.0F, 114.0F, 115.0F};

        float value = clantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_FLT(value, 15.0F, 1.0e-5F, "clantp_ computes the lower active subset infinity norm");
        ASSERT_EQ_FLT(rwork[0], 111.0F, 1.0e-5F, "clantp_ preserves the lower packed layout work buffer start");
        ASSERT_EQ_FLT(rwork[4], 115.0F, 1.0e-5F, "clantp_ preserves the lower packed layout work buffer end");
    }
}

static void test_clantp_detects_invalid_norm_packed_layout(void) {
    TEST_CASE("Detects an invalid norm selector in packed layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F),
                                FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float rwork[5] = {121.0F, 122.0F, 123.0F, 124.0F, 125.0F};

        float value = clantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_FLT(value, sqrtf(91.0F), 1.0e-5F, "clantp_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_FLT(rwork[0], 121.0F, 1.0e-5F, "clantp_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(rwork[4], 125.0F, 1.0e-5F, "clantp_ preserves the invalid norm work buffer end");
    }
}

static void test_clantp_detects_invalid_uplo_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in packed layout by using the lower active subset");
    {
        char norm = 'I';
        char uplo = 'X';
        char diag = 'N';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(4.0F, 0.0F),
                                FC(3.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float rwork[5] = {131.0F, 132.0F, 133.0F, 134.0F, 135.0F};

        float value = clantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_FLT(value, 15.0F, 1.0e-5F,
                      "clantp_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_FLT(rwork[0], 131.0F, 1.0e-5F, "clantp_ preserves the invalid uplo work buffer start");
        ASSERT_EQ_FLT(rwork[4], 135.0F, 1.0e-5F, "clantp_ preserves the invalid uplo work buffer end");
    }
}

static void test_clantp_detects_invalid_diag_packed_layout(void) {
    TEST_CASE("Detects an invalid diag selector in packed layout by treating the diagonal as non-unit");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'X';
        int n = 2;
        float _Complex ap[3] = {FC(7.0F, 0.0F), FC(1.0F, 0.0F), FC(9.0F, 0.0F)};
        float rwork[4] = {141.0F, 142.0F, 143.0F, 144.0F};

        float value = clantp_(&norm, &uplo, &diag, &n, ap, rwork);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F, "clantp_ treats an invalid diag selector as non-unit");
        ASSERT_EQ_FLT(rwork[0], 141.0F, 1.0e-5F, "clantp_ preserves the invalid diag work buffer start");
        ASSERT_EQ_FLT(rwork[3], 144.0F, 1.0e-5F, "clantp_ preserves the invalid diag work buffer end");
    }
}

int main(void) {
    test_clantp_upper_subset_packed_layout();
    test_clantp_lower_subset_packed_layout();
    test_clantp_detects_invalid_norm_packed_layout();
    test_clantp_detects_invalid_uplo_packed_layout();
    test_clantp_detects_invalid_diag_packed_layout();
    print_test_summary("clantp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}