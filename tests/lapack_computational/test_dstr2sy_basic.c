/* Test for dstr2sy_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dstr2sy_(char *uplo, char *trans, int *n, double *a, int *lda, double *b, int *ldb, int *info);

static void test_dstr2sy_basic(void) {
    TEST_SUITE("dstr2sy_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'X';
        char trans = 'N';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double b[1] = {2.0};
        int ldb = 0;
        int info = 0;

        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "dstr2sy_ invalid uplo info");

        uplo = 'U';
        trans = 'X';
        info = 0;
        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "dstr2sy_ invalid trans info");

        trans = 'N';
        n = -1;
        info = 0;
        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-3, info, "dstr2sy_ negative n info");

        n = 2;
        lda = 1;
        info = 0;
        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-5, info, "dstr2sy_ short lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-7, info, "dstr2sy_ short ldb info");
    }

    TEST_CASE("zero-size input succeeds without touching output");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double b[1] = {7.0};
        int ldb = 0;
        int info = -1;

        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "dstr2sy_ zero-size info");
        ASSERT_EQ_DBL(7.0, b[0], 0.0, "dstr2sy_ zero-size preserves b");
    }

    TEST_CASE("valid input copies only the upper triangle regardless of flag meaning");
    {
        char uplo = 'L';
        char trans = 'T';
        int n = 3;
        double a[9] = {1.0, 4.0, 7.0, 2.0, 5.0, 8.0, 3.0, 6.0, 9.0};
        int lda = 3;
        double b[9] = {-1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0};
        int ldb = 3;
        int info = -1;

        dstr2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "dstr2sy_ valid info");
        ASSERT_EQ_DBL(1.0, b[0], 0.0, "dstr2sy_ valid b(0,0)");
        ASSERT_EQ_DBL(-1.0, b[1], 0.0, "dstr2sy_ valid preserves b(1,0)");
        ASSERT_EQ_DBL(-1.0, b[2], 0.0, "dstr2sy_ valid preserves b(2,0)");
        ASSERT_EQ_DBL(2.0, b[3], 0.0, "dstr2sy_ valid b(0,1)");
        ASSERT_EQ_DBL(5.0, b[4], 0.0, "dstr2sy_ valid b(1,1)");
        ASSERT_EQ_DBL(-1.0, b[5], 0.0, "dstr2sy_ valid preserves b(2,1)");
        ASSERT_EQ_DBL(3.0, b[6], 0.0, "dstr2sy_ valid b(0,2)");
        ASSERT_EQ_DBL(6.0, b[7], 0.0, "dstr2sy_ valid b(1,2)");
        ASSERT_EQ_DBL(9.0, b[8], 0.0, "dstr2sy_ valid b(2,2)");
    }
}

int main(void) {
    srand(42);
    test_dstr2sy_basic();
    print_test_summary("dstr2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
