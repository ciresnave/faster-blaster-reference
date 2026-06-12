/* Additional deterministic tests for dlaset_. */
#include "../test_common.h"

extern void dlaset_(char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *lda);

static void test_dlaset_upper_subset_nonunit_layout(void) {
    TEST_SUITE("dlaset_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout updates only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        double alpha = 4.0;
        double beta = 9.0;
        double a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = -7.0;
        }

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 9.0, 1.0e-12, "dlaset_ writes the upper subset diagonal entry");
        ASSERT_EQ_DBL(a[5], 4.0, 1.0e-12, "dlaset_ writes the first upper subset off-diagonal entry");
        ASSERT_EQ_DBL(a[11], 4.0, 1.0e-12, "dlaset_ writes the second upper subset off-diagonal entry");
        ASSERT_EQ_DBL(a[17], 4.0, 1.0e-12, "dlaset_ writes the final upper subset off-diagonal entry");
        ASSERT_EQ_DBL(a[1], -7.0, 1.0e-12, "dlaset_ preserves lower subset entries in upper mode");
        ASSERT_EQ_DBL(a[3], -7.0, 1.0e-12, "dlaset_ preserves upper subset padding rows");
        ASSERT_EQ_DBL(a[19], -7.0, 1.0e-12, "dlaset_ preserves the final upper subset padding entry");
    }
}

static void test_dlaset_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout updates only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        double alpha = -3.0;
        double beta = 5.0;
        double a[18];

        for (int index = 0; index < 18; ++index) {
            a[index] = 11.0;
        }

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 5.0, 1.0e-12, "dlaset_ writes the lower subset diagonal entry");
        ASSERT_EQ_DBL(a[1], -3.0, 1.0e-12, "dlaset_ writes the first lower subset off-diagonal entry");
        ASSERT_EQ_DBL(a[3], -3.0, 1.0e-12, "dlaset_ writes the tall lower subset entry");
        ASSERT_EQ_DBL(a[15], -3.0, 1.0e-12, "dlaset_ writes the final lower subset off-diagonal entry");
        ASSERT_EQ_DBL(a[6], 11.0, 1.0e-12, "dlaset_ preserves upper subset entries in lower mode");
        ASSERT_EQ_DBL(a[4], 11.0, 1.0e-12, "dlaset_ preserves lower subset padding rows");
        ASSERT_EQ_DBL(a[17], 11.0, 1.0e-12, "dlaset_ preserves the final lower subset padding entry");
    }
}

static void test_dlaset_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by writing the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        double alpha = 1.5;
        double beta = -2.0;
        double a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = 33.0;
        }

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], -2.0, 1.0e-12, "dlaset_ writes the invalid full subset diagonal entry");
        ASSERT_EQ_DBL(a[1], 1.5, 1.0e-12, "dlaset_ writes the invalid full subset lower entry");
        ASSERT_EQ_DBL(a[5], 1.5, 1.0e-12, "dlaset_ writes the invalid full subset upper entry");
        ASSERT_EQ_DBL(a[12], -2.0, 1.0e-12, "dlaset_ writes the final invalid full subset diagonal entry");
        ASSERT_EQ_DBL(a[18], 33.0, 1.0e-12, "dlaset_ preserves invalid subset padding rows");
        ASSERT_EQ_DBL(a[19], 33.0, 1.0e-12, "dlaset_ preserves the final invalid subset padding entry");
    }
}

static void test_dlaset_full_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase a writes the full active subset in a non-unit stride layout");
    {
        char uplo = 'a';
        int m = 2;
        int n = 4;
        int lda = 5;
        double alpha = 2.25;
        double beta = 7.0;
        double a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = -8.0;
        }

        dlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(a[0], 7.0, 1.0e-12, "dlaset_ writes the first full subset diagonal entry");
        ASSERT_EQ_DBL(a[1], 2.25, 1.0e-12, "dlaset_ writes the full subset lower entry");
        ASSERT_EQ_DBL(a[6], 7.0, 1.0e-12, "dlaset_ writes the second full subset diagonal entry");
        ASSERT_EQ_DBL(a[16], 2.25, 1.0e-12, "dlaset_ writes the trailing full subset entry");
        ASSERT_EQ_DBL(a[2], -8.0, 1.0e-12, "dlaset_ preserves full subset padding rows");
        ASSERT_EQ_DBL(a[19], -8.0, 1.0e-12, "dlaset_ preserves the final full subset padding entry");
    }
}

int main(void) {
    test_dlaset_upper_subset_nonunit_layout();
    test_dlaset_lower_subset_nonunit_layout();
    test_dlaset_detects_invalid_uplo_nonunit_layout();
    test_dlaset_full_subset_nonunit_layout();
    print_test_summary("dlaset_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}