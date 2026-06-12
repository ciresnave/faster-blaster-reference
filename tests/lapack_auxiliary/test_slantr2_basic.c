/* Deterministic tests for slantr2_. */
#include "../test_common.h"

extern float slantr2_(char *norm, char *uplo, char *diag, int *m, int *n, float *a, int *lda);

static void test_slantr2_basic(void) {
    TEST_SUITE("slantr2_ basic");

    TEST_CASE("non-unit upper storage returns the current M one and I norms");
    {
        char max_norm = 'M';
        char one_norm = '1';
        char inf_norm = 'I';
        char upper = 'U';
        char nonunit = 'N';
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {3.0F, 0.0F, 4.0F, 5.0F};

        ASSERT_EQ_FLT(slantr2_(&max_norm, &upper, &nonunit, &m, &n, a, &lda), 4.0F, 1.0e-6F,
                      "slantr2_ M norm ignores diagonal in this implementation");
        ASSERT_EQ_FLT(slantr2_(&one_norm, &upper, &nonunit, &m, &n, a, &lda), 4.0F, 1.0e-6F,
                      "slantr2_ 1 norm uses stored upper off-diagonal entries");
        ASSERT_EQ_FLT(slantr2_(&inf_norm, &upper, &nonunit, &m, &n, a, &lda), 7.0F, 1.0e-6F,
                      "slantr2_ I norm uses row sums over stored upper entries");
    }

    TEST_CASE("unit upper storage returns the current M and F norms");
    {
        char max_norm = 'M';
        char frob_norm = 'F';
        char upper = 'U';
        char unit = 'U';
        int m = 2;
        int n = 2;
        int lda = 2;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        ASSERT_EQ_FLT(slantr2_(&max_norm, &upper, &unit, &m, &n, a, &lda), 1.0F, 0.0F,
                      "slantr2_ unit diagonal contributes one to the M norm");
        ASSERT_EQ_FLT(slantr2_(&frob_norm, &upper, &unit, &m, &n, a, &lda), sqrtf(2.0F), 1.0e-6F,
                      "slantr2_ unit diagonal contributes kmax before sqrt in the F norm");
    }

    TEST_CASE("non-positive dimensions return zero");
    {
        char norm = 'M';
        char upper = 'U';
        char nonunit = 'N';
        int zero = 0;
        int lda = 1;
        float a[1] = {9.0F};

        ASSERT_EQ_FLT(slantr2_(&norm, &upper, &nonunit, &zero, &zero, a, &lda), 0.0F, 0.0F, "slantr2_ zero dimensions");
    }
}

int main(void) {
    srand(42);
    test_slantr2_basic();
    print_test_summary("slantr2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
