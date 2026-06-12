/* Deterministic tests for dlantr2_. */
#include "../test_common.h"

extern double dlantr2_(char *norm, char *uplo, char *diag, int *m, int *n, double *a, int *lda, double *work);

static void test_dlantr2_basic(void) {
    TEST_SUITE("dlantr2_ basic");

    TEST_CASE("non-unit upper storage returns the current M norm");
    {
        char max_norm = 'M';
        char upper = 'U';
        char nonunit = 'N';
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {3.0, 0.0, 4.0, 5.0};
        double work[2] = {9.0, 8.0};

        ASSERT_EQ_DBL(dlantr2_(&max_norm, &upper, &nonunit, &m, &n, a, &lda, work), 5.0, 1.0e-12,
                      "dlantr2_ M norm includes the diagonal for upper storage");
        ASSERT_EQ_DBL(work[0], 9.0, 0.0, "work[0] unchanged for M norm");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "work[1] unchanged for M norm");
    }

    TEST_CASE("unit lower storage returns the current O and I norms");
    {
        char one_norm = 'O';
        char inf_norm = 'I';
        char lower = 'L';
        char unit = 'U';
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[4] = {3.0, 4.0, 5.0, 6.0};
        double work[2] = {9.0, 8.0};

        ASSERT_EQ_DBL(dlantr2_(&one_norm, &lower, &unit, &m, &n, a, &lda, work), 5.0, 1.0e-12,
                      "dlantr2_ O norm uses unit diagonal plus subdiagonal entries");

        work[0] = 9.0;
        work[1] = 8.0;
        ASSERT_EQ_DBL(dlantr2_(&inf_norm, &lower, &unit, &m, &n, a, &lda, work), 5.0, 1.0e-12,
                      "dlantr2_ I norm uses the accumulated work array");
        ASSERT_EQ_DBL(work[0], 1.0, 0.0, "dlantr2_ resets and fills work[0]");
        ASSERT_EQ_DBL(work[1], 5.0, 0.0, "dlantr2_ resets and fills work[1]");
    }

    TEST_CASE("null storage or zero dimensions return zero");
    {
        char norm = 'M';
        char upper = 'U';
        char nonunit = 'N';
        int m = 2;
        int zero = 0;
        int lda = 2;
        double a[4] = {3.0, 0.0, 4.0, 5.0};
        double work[2] = {0.0, 0.0};

        ASSERT_EQ_DBL(dlantr2_(&norm, &upper, &nonunit, &m, &zero, a, &lda, work), 0.0, 0.0, "dlantr2_ zero n");
        ASSERT_EQ_DBL(dlantr2_(&norm, &upper, &nonunit, &m, &m, NULL, &lda, work), 0.0, 0.0, "dlantr2_ null a");
    }
}

int main(void) {
    srand(42);
    test_dlantr2_basic();
    print_test_summary("dlantr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
