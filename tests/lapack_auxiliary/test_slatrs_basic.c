/* Deterministic tests for slatrs_. */
#include "../test_common.h"

extern void slatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x,
                    float *scale, float *cnorm, int *info);

static void test_slatrs_basic(void) {
    TEST_SUITE("slatrs_ basic");

    TEST_CASE("Solves an upper triangular system and computes cnorm");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 3;
        int lda = 3;
        float a[9] = {2.0F, 0.0F, 0.0F, 1.0F, 3.0F, 0.0F, 0.0F, -1.0F, 4.0F};
        float x[3] = {5.0F, 5.0F, 8.0F};
        float scale = 0.0F;
        float cnorm[3] = {0.0F, 0.0F, 0.0F};
        int info = 0;

        slatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "slatrs_ succeeds for a simple upper system");
        ASSERT_EQ_FLT(scale, 1.0F, 0.0F, "slatrs_ leaves scale unchanged for a well-scaled solve");
        ASSERT_EQ_FLT(x[0], 4.0F / 3.0F, 1.0e-6F, "slatrs_ computes x(1)");
        ASSERT_EQ_FLT(x[1], 7.0F / 3.0F, 1.0e-6F, "slatrs_ computes x(2)");
        ASSERT_EQ_FLT(x[2], 2.0F, 1.0e-6F, "slatrs_ computes x(3)");
        ASSERT_EQ_FLT(cnorm[0], 0.0F, 0.0F, "slatrs_ computes cnorm for column 1");
        ASSERT_EQ_FLT(cnorm[1], 1.0F, 0.0F, "slatrs_ computes cnorm for column 2");
        ASSERT_EQ_FLT(cnorm[2], 1.0F, 0.0F, "slatrs_ computes cnorm for column 3");
    }

    TEST_CASE("Rejects an invalid leading dimension");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        int lda = 1;
        float a[1] = {0.0F};
        float x[2] = {0.0F, 0.0F};
        float scale = 0.0F;
        float cnorm[2] = {0.0F, 0.0F};
        int info = 0;

        slatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(-7, info, "slatrs_ reports an invalid lda");
    }
}

int main(void) {
    srand(42);
    test_slatrs_basic();
    print_test_summary("slatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
