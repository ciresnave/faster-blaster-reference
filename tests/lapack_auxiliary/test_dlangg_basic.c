/* Deterministic tests for dlangg_. */
#include "../test_common.h"

extern double dlangg_(char *norm, int *n, double *a, int *lda, double *b, int *ldb);

static void test_dlangg_basic(void) {
    TEST_SUITE("dlangg_ basic");

    TEST_CASE("returns the current M F I and one norms of both matrices together");
    {
        char max_norm = 'M';
        char frob_norm = 'F';
        char inf_norm = 'I';
        char one_norm = '1';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 3.0, -2.0, -4.0};
        double b[4] = {5.0, -7.0, 6.0, 8.0};

        ASSERT_EQ_DBL(dlangg_(&max_norm, &n, a, &lda, b, &ldb), 8.0, 1.0e-12, "dlangg_ M norm");
        ASSERT_EQ_DBL(dlangg_(&frob_norm, &n, a, &lda, b, &ldb), sqrt(204.0), 1.0e-12, "dlangg_ F norm");
        ASSERT_EQ_DBL(dlangg_(&inf_norm, &n, a, &lda, b, &ldb), 22.0, 1.0e-12, "dlangg_ I norm");
        ASSERT_EQ_DBL(dlangg_(&one_norm, &n, a, &lda, b, &ldb), 20.0, 1.0e-12, "dlangg_ 1 norm");
    }

    TEST_CASE("non-positive dimension returns zero");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        double a[1] = {9.0};
        double b[1] = {8.0};

        ASSERT_EQ_DBL(dlangg_(&norm, &n, a, &lda, b, &ldb), 0.0, 0.0, "dlangg_ zero n");
    }
}

int main(void) {
    srand(42);
    test_dlangg_basic();
    print_test_summary("dlangg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}