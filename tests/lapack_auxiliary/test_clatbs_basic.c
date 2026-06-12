/* Deterministic tests for clatbs_. */
#include "../test_common.h"

extern void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab, int *ldab,
                    float _Complex *x, float *scale, float *cnorm, int *info);

static void assert_clatbs_close(float _Complex actual, float _Complex expected, float tolerance, const char *message) {
    ASSERT_TRUE(cabsf(actual - expected) <= tolerance, message);
}

static void test_clatbs_basic(void) {
    TEST_SUITE("clatbs_ basic");

    TEST_CASE("Solves a lower complex triangular band system");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        float _Complex ab[4] = {csetf(2.0F, 0.0F), csetf(1.0F, 1.0F), csetf(3.0F, -1.0F), csetf(0.0F, 0.0F)};
        float _Complex x[2] = {csetf(2.0F, -2.0F), csetf(9.0F, 1.0F)};
        float scale = 0.0F;
        float cnorm[2] = {0.0F, 0.0F};
        int info = 0;

        clatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "clatbs_ succeeds for a lower complex band solve");
        ASSERT_EQ_FLT(scale, 1.0F, 0.0F, "clatbs_ leaves the band solve scale unchanged");
        assert_clatbs_close(x[0], csetf(1.0F, -1.0F), 1.0e-5F, "clatbs_ computes x(1)");
        assert_clatbs_close(x[1], csetf(2.0F, 1.0F), 1.0e-5F, "clatbs_ computes x(2)");
        ASSERT_EQ_FLT(cnorm[0], 2.0F, 0.0F, "clatbs_ computes complex cnorm(1)");
        ASSERT_EQ_FLT(cnorm[1], 0.0F, 0.0F, "clatbs_ computes complex cnorm(2)");
    }
}

int main(void) {
    srand(42);
    test_clatbs_basic();
    print_test_summary("clatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
