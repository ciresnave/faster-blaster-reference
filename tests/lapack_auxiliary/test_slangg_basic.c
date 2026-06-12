/* Deterministic tests for slangg_. */
#include "../test_common.h"

extern float slangg_(char *norm, int *n, float *a, int *lda, float *b, int *ldb);

static void test_slangg_basic(void) {
    TEST_SUITE("slangg_ basic");

    TEST_CASE("returns the current M F I and one norms of both matrices together");
    {
        char max_norm = 'M';
        char frob_norm = 'F';
        char inf_norm = 'I';
        char one_norm = '1';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        float a[4] = {1.0F, 3.0F, -2.0F, -4.0F};
        float b[4] = {5.0F, -7.0F, 6.0F, 8.0F};

        ASSERT_EQ_FLT(slangg_(&max_norm, &n, a, &lda, b, &ldb), 8.0F, 1.0e-6F, "slangg_ M norm");
        ASSERT_EQ_FLT(slangg_(&frob_norm, &n, a, &lda, b, &ldb), sqrtf(204.0F), 1.0e-5F, "slangg_ F norm");
        ASSERT_EQ_FLT(slangg_(&inf_norm, &n, a, &lda, b, &ldb), 22.0F, 1.0e-6F, "slangg_ I norm");
        ASSERT_EQ_FLT(slangg_(&one_norm, &n, a, &lda, b, &ldb), 20.0F, 1.0e-6F, "slangg_ 1 norm");
    }

    TEST_CASE("non-positive dimension returns zero");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        int ldb = 1;
        float a[1] = {9.0F};
        float b[1] = {8.0F};

        ASSERT_EQ_FLT(slangg_(&norm, &n, a, &lda, b, &ldb), 0.0F, 0.0F, "slangg_ zero n");
    }
}

int main(void) {
    srand(42);
    test_slangg_basic();
    print_test_summary("slangg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}