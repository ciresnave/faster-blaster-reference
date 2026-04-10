/* Tests for dlaset_ */
#include "../test_common.h"

extern void dlaset_(char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *lda);

static void test_dlaset_full_rectangular(void) {
    TEST_SUITE("dlaset_ full rectangular");
    TEST_CASE("Full 3x2 matrix uses alpha off-diagonal and beta on diagonal");
    {
        char uplo = 'A';
        int m = 3;
        int n = 2;
        int lda = 3;
        double alpha = -1.5;
        double beta = 8.0;
        double a[6] = {77.0, 77.0, 77.0, 77.0, 77.0, 77.0};

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 8.0, 1.0e-12, "a00");
        ASSERT_EQ_DBL(a[1], -1.5, 1.0e-12, "a10");
        ASSERT_EQ_DBL(a[2], -1.5, 1.0e-12, "a20");
        ASSERT_EQ_DBL(a[3], -1.5, 1.0e-12, "a01");
        ASSERT_EQ_DBL(a[4], 8.0, 1.0e-12, "a11");
        ASSERT_EQ_DBL(a[5], -1.5, 1.0e-12, "a21");
    }
}

static void test_dlaset_upper(void) {
    TEST_SUITE("dlaset_ upper");
    TEST_CASE("Upper triangle write leaves lower triangle untouched");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        double alpha = 2.0;
        double beta = 6.0;
        double a[9];

        for (int i = 0; i < 9; i++) {
            a[i] = -9.0;
        }

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 6.0, 1.0e-12, "diag00");
        ASSERT_EQ_DBL(a[4], 6.0, 1.0e-12, "diag11");
        ASSERT_EQ_DBL(a[8], 6.0, 1.0e-12, "diag22");
        ASSERT_EQ_DBL(a[3], 2.0, 1.0e-12, "upper01");
        ASSERT_EQ_DBL(a[6], 2.0, 1.0e-12, "upper02");
        ASSERT_EQ_DBL(a[7], 2.0, 1.0e-12, "upper12");
        ASSERT_EQ_DBL(a[1], -9.0, 1.0e-12, "lower10 unchanged");
        ASSERT_EQ_DBL(a[2], -9.0, 1.0e-12, "lower20 unchanged");
        ASSERT_EQ_DBL(a[5], -9.0, 1.0e-12, "lower21 unchanged");
    }
}

static void test_dlaset_lower_lowercase(void) {
    TEST_SUITE("dlaset_ lower");
    TEST_CASE("Lowercase l updates lower triangle and preserves upper");
    {
        char uplo = 'l';
        int m = 3;
        int n = 3;
        int lda = 3;
        double alpha = 3.5;
        double beta = -4.0;
        double a[9];

        for (int i = 0; i < 9; i++) {
            a[i] = 10.0;
        }

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], -4.0, 1.0e-12, "diag00");
        ASSERT_EQ_DBL(a[4], -4.0, 1.0e-12, "diag11");
        ASSERT_EQ_DBL(a[8], -4.0, 1.0e-12, "diag22");
        ASSERT_EQ_DBL(a[1], 3.5, 1.0e-12, "lower10");
        ASSERT_EQ_DBL(a[2], 3.5, 1.0e-12, "lower20");
        ASSERT_EQ_DBL(a[5], 3.5, 1.0e-12, "lower21");
        ASSERT_EQ_DBL(a[3], 10.0, 1.0e-12, "upper01 unchanged");
        ASSERT_EQ_DBL(a[6], 10.0, 1.0e-12, "upper02 unchanged");
        ASSERT_EQ_DBL(a[7], 10.0, 1.0e-12, "upper12 unchanged");
    }
}

static void test_dlaset_zero_size(void) {
    TEST_SUITE("dlaset_ zero size");
    TEST_CASE("Zero columns returns without touching storage");
    {
        char uplo = 'A';
        int m = 3;
        int n = 0;
        int lda = 3;
        double alpha = 2.0;
        double beta = 5.0;
        double a[1] = {321.0};

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 321.0, 1.0e-12, "storage unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlaset_full_rectangular();
    test_dlaset_upper();
    test_dlaset_lower_lowercase();
    test_dlaset_zero_size();
    print_test_summary("dlaset_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
