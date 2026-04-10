/* Tests for slaset_ */
#include "../test_common.h"

extern void slaset_(char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *lda);

static void test_slaset_full_rectangular(void) {
    TEST_SUITE("slaset_ full rectangular");
    TEST_CASE("Full 2x3 matrix uses alpha off-diagonal and beta on diagonal");
    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 2;
        float alpha = 1.25f;
        float beta = -2.5f;
        float a[6] = {99.0f, 99.0f, 99.0f, 99.0f, 99.0f, 99.0f};

        slaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(a[0], -2.5f, 1.0e-6f, "a00");
        ASSERT_EQ_FLT(a[1], 1.25f, 1.0e-6f, "a10");
        ASSERT_EQ_FLT(a[2], 1.25f, 1.0e-6f, "a01");
        ASSERT_EQ_FLT(a[3], -2.5f, 1.0e-6f, "a11");
        ASSERT_EQ_FLT(a[4], 1.25f, 1.0e-6f, "a02");
        ASSERT_EQ_FLT(a[5], 1.25f, 1.0e-6f, "a12");
    }
}

static void test_slaset_upper_lowercase(void) {
    TEST_SUITE("slaset_ upper");
    TEST_CASE("Lowercase u sets upper off-diagonal and leaves lower unchanged");
    {
        char uplo = 'u';
        int m = 3;
        int n = 3;
        int lda = 3;
        float alpha = 4.0f;
        float beta = 9.0f;
        float a[9];

        for (int i = 0; i < 9; i++) {
            a[i] = -7.0f;
        }

        slaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(a[0], 9.0f, 1.0e-6f, "diag00");
        ASSERT_EQ_FLT(a[4], 9.0f, 1.0e-6f, "diag11");
        ASSERT_EQ_FLT(a[8], 9.0f, 1.0e-6f, "diag22");
        ASSERT_EQ_FLT(a[3], 4.0f, 1.0e-6f, "upper01");
        ASSERT_EQ_FLT(a[6], 4.0f, 1.0e-6f, "upper02");
        ASSERT_EQ_FLT(a[7], 4.0f, 1.0e-6f, "upper12");
        ASSERT_EQ_FLT(a[1], -7.0f, 1.0e-6f, "lower10 unchanged");
        ASSERT_EQ_FLT(a[2], -7.0f, 1.0e-6f, "lower20 unchanged");
        ASSERT_EQ_FLT(a[5], -7.0f, 1.0e-6f, "lower21 unchanged");
    }
}

static void test_slaset_lower(void) {
    TEST_SUITE("slaset_ lower");
    TEST_CASE("Upper entries stay unchanged when only lower is written");
    {
        char uplo = 'L';
        int m = 3;
        int n = 3;
        int lda = 3;
        float alpha = -3.0f;
        float beta = 5.0f;
        float a[9];

        for (int i = 0; i < 9; i++) {
            a[i] = 11.0f;
        }

        slaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(a[0], 5.0f, 1.0e-6f, "diag00");
        ASSERT_EQ_FLT(a[4], 5.0f, 1.0e-6f, "diag11");
        ASSERT_EQ_FLT(a[8], 5.0f, 1.0e-6f, "diag22");
        ASSERT_EQ_FLT(a[1], -3.0f, 1.0e-6f, "lower10");
        ASSERT_EQ_FLT(a[2], -3.0f, 1.0e-6f, "lower20");
        ASSERT_EQ_FLT(a[5], -3.0f, 1.0e-6f, "lower21");
        ASSERT_EQ_FLT(a[3], 11.0f, 1.0e-6f, "upper01 unchanged");
        ASSERT_EQ_FLT(a[6], 11.0f, 1.0e-6f, "upper02 unchanged");
        ASSERT_EQ_FLT(a[7], 11.0f, 1.0e-6f, "upper12 unchanged");
    }
}

static void test_slaset_zero_size(void) {
    TEST_SUITE("slaset_ zero size");
    TEST_CASE("Zero rows returns without touching storage");
    {
        char uplo = 'A';
        int m = 0;
        int n = 3;
        int lda = 1;
        float alpha = 1.0f;
        float beta = 2.0f;
        float a[1] = {123.0f};

        slaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(a[0], 123.0f, 1.0e-6f, "storage unchanged");
    }
}

int main(void) {
    srand(42);
    test_slaset_full_rectangular();
    test_slaset_upper_lowercase();
    test_slaset_lower();
    test_slaset_zero_size();
    print_test_summary("slaset_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
