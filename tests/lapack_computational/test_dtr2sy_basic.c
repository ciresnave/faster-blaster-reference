/* Deterministic tests for dtr2sy_. */
#include "../test_common.h"

extern void dtr2sy_(char *uplo, char *diag, int *n, double *a, int *lda, double *b, int *ldb);

static void test_dtr2sy_basic(void) {
    TEST_SUITE("dtr2sy_ basic");

    TEST_CASE("Copies upper triangle to full symmetric output");
    {
        char uplo = 'U';
        char diag = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 9.0, 2.0, 3.0};
        double b[4] = {0.0, 0.0, 0.0, 0.0};

        dtr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dtr2sy upper (0,0)");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0E-12, "dtr2sy upper mirrored lower");
        ASSERT_EQ_DBL(b[2], 2.0, 1.0E-12, "dtr2sy upper stored upper");
        ASSERT_EQ_DBL(b[3], 3.0, 1.0E-12, "dtr2sy upper (1,1)");
    }

    TEST_CASE("Copies lower triangle to full symmetric output");
    {
        char uplo = 'L';
        char diag = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[4] = {4.0, 5.0, 8.0, 6.0};
        double b[4] = {0.0, 0.0, 0.0, 0.0};

        dtr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 4.0, 1.0E-12, "dtr2sy lower (0,0)");
        ASSERT_EQ_DBL(b[1], 5.0, 1.0E-12, "dtr2sy lower stored lower");
        ASSERT_EQ_DBL(b[2], 5.0, 1.0E-12, "dtr2sy lower mirrored upper");
        ASSERT_EQ_DBL(b[3], 6.0, 1.0E-12, "dtr2sy lower (1,1)");
    }

    TEST_CASE("Unit diagonal overrides source diagonal entries");
    {
        char uplo = 'U';
        char diag = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[4] = {7.0, 0.0, 2.5, 8.0};
        double b[4] = {0.0, 0.0, 0.0, 0.0};

        dtr2sy_(&uplo, &diag, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 1.0, 1.0E-12, "dtr2sy unit diagonal (0,0)");
        ASSERT_EQ_DBL(b[1], 2.5, 1.0E-12, "dtr2sy unit diagonal mirrored lower");
        ASSERT_EQ_DBL(b[2], 2.5, 1.0E-12, "dtr2sy unit diagonal stored upper");
        ASSERT_EQ_DBL(b[3], 1.0, 1.0E-12, "dtr2sy unit diagonal (1,1)");
    }
}

int main(void) {
    srand(42);
    test_dtr2sy_basic();
    print_test_summary("dtr2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
