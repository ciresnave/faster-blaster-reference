/* Deterministic tests for slatbs_. */
#include "../test_common.h"

extern void slatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab, float *x,
                    float *scale, float *cnorm, int *info);

static void test_slatbs_basic(void) {
    TEST_SUITE("slatbs_ basic");

    TEST_CASE("Solves an upper triangular band system and computes cnorm");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        float ab[6] = {0.0F, 2.0F, 1.0F, 3.0F, -1.0F, 4.0F};
        float x[3] = {5.0F, 5.0F, 8.0F};
        float scale = 0.0F;
        float cnorm[3] = {0.0F, 0.0F, 0.0F};
        int info = 0;

        slatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "slatbs_ succeeds for an upper band solve");
        ASSERT_EQ_FLT(scale, 1.0F, 0.0F, "slatbs_ leaves scale unchanged for a well-scaled band solve");
        ASSERT_EQ_FLT(x[0], 4.0F / 3.0F, 1.0e-6F, "slatbs_ computes x(1)");
        ASSERT_EQ_FLT(x[1], 7.0F / 3.0F, 1.0e-6F, "slatbs_ computes x(2)");
        ASSERT_EQ_FLT(x[2], 2.0F, 1.0e-6F, "slatbs_ computes x(3)");
        ASSERT_EQ_FLT(cnorm[0], 0.0F, 0.0F, "slatbs_ computes cnorm for column 1");
        ASSERT_EQ_FLT(cnorm[1], 1.0F, 0.0F, "slatbs_ computes cnorm for column 2");
        ASSERT_EQ_FLT(cnorm[2], 1.0F, 0.0F, "slatbs_ computes cnorm for column 3");
    }

    TEST_CASE("Rejects an invalid band leading dimension");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        int kd = 1;
        int ldab = 1;
        float ab[2] = {0.0F, 0.0F};
        float x[2] = {0.0F, 0.0F};
        float scale = 0.0F;
        float cnorm[2] = {0.0F, 0.0F};
        int info = 0;

        slatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(-8, info, "slatbs_ reports an invalid ldab");
    }
}

int main(void) {
    srand(42);
    test_slatbs_basic();
    print_test_summary("slatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
