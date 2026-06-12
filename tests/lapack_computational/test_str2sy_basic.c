/* Test for str2sy_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_str2sy_basic(void) {
    TEST_SUITE("str2sy_ basic");

    TEST_CASE("invalid parameters report the documented argument index");
    {
        char uplo = 'X';
        char trans = 'N';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float b[1] = {2.0F};
        int ldb = 0;
        int info = 0;

        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-1, info, "str2sy_ invalid uplo info");

        uplo = 'U';
        trans = 'X';
        info = 0;
        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-2, info, "str2sy_ invalid trans info");

        trans = 'N';
        n = -1;
        info = 0;
        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-3, info, "str2sy_ negative n info");

        n = 2;
        lda = 1;
        info = 0;
        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-5, info, "str2sy_ short lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(-7, info, "str2sy_ short ldb info");
    }

    TEST_CASE("zero-size input succeeds without touching output");
    {
        char uplo = 'U';
        char trans = 'N';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float b[1] = {7.0F};
        int ldb = 0;
        int info = -1;

        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(0, info, "str2sy_ zero-size info");
        ASSERT_EQ_FLT(7.0F, b[0], 0.0F, "str2sy_ zero-size preserves b");
    }

    TEST_CASE("valid input copies only the upper triangle regardless of flag meaning");
    {
        char uplo = 'L';
        char trans = 'T';
        int n = 3;
        float a[9] = {1.0F, 4.0F, 7.0F, 2.0F, 5.0F, 8.0F, 3.0F, 6.0F, 9.0F};
        int lda = 3;
        float b[9] = {-1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F, -1.0F};
        int ldb = 3;
        int info = -1;

        str2sy_(&uplo, &trans, &n, a, &lda, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "str2sy_ valid info");
        ASSERT_EQ_FLT(1.0F, b[0], 0.0F, "str2sy_ valid b(0,0)");
        ASSERT_EQ_FLT(-1.0F, b[1], 0.0F, "str2sy_ valid preserves b(1,0)");
        ASSERT_EQ_FLT(-1.0F, b[2], 0.0F, "str2sy_ valid preserves b(2,0)");
        ASSERT_EQ_FLT(2.0F, b[3], 0.0F, "str2sy_ valid b(0,1)");
        ASSERT_EQ_FLT(5.0F, b[4], 0.0F, "str2sy_ valid b(1,1)");
        ASSERT_EQ_FLT(-1.0F, b[5], 0.0F, "str2sy_ valid preserves b(2,1)");
        ASSERT_EQ_FLT(3.0F, b[6], 0.0F, "str2sy_ valid b(0,2)");
        ASSERT_EQ_FLT(6.0F, b[7], 0.0F, "str2sy_ valid b(1,2)");
        ASSERT_EQ_FLT(9.0F, b[8], 0.0F, "str2sy_ valid b(2,2)");
    }
}

int main(void) {
    srand(42);
    test_str2sy_basic();
    print_test_summary("str2sy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
