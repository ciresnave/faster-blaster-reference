/* Deterministic tests for clatps_. */
#include "../test_common.h"

extern void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap, float _Complex *x,
                    float *scale, float *cnorm, int *info);

static void assert_clatps_close(float _Complex actual, float _Complex expected, float tolerance, const char *message) {
    ASSERT_TRUE(cabsf(actual - expected) <= tolerance, message);
}

static void test_clatps_basic(void) {
    TEST_SUITE("clatps_ basic");

    TEST_CASE("Solves a lower complex packed triangular system");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        float _Complex ap[3] = {csetf(2.0F, 0.0F), csetf(1.0F, 1.0F), csetf(3.0F, -1.0F)};
        float _Complex x[2] = {csetf(2.0F, -2.0F), csetf(9.0F, 1.0F)};
        float scale = 0.0F;
        float cnorm[2] = {0.0F, 0.0F};
        int info = 0;

        clatps_(&uplo, &trans, &diag, &normin, &n, ap, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "clatps_ succeeds for a lower complex packed solve");
        ASSERT_EQ_FLT(scale, 1.0F, 0.0F, "clatps_ leaves scale unchanged");
        assert_clatps_close(x[0], csetf(1.0F, -1.0F), 1.0e-5F, "clatps_ computes x(1)");
        assert_clatps_close(x[1], csetf(2.0F, 1.0F), 1.0e-5F, "clatps_ computes x(2)");
        ASSERT_EQ_FLT(cnorm[0], 2.0F, 0.0F, "clatps_ computes abs1 cnorm(1)");
        ASSERT_EQ_FLT(cnorm[1], 0.0F, 0.0F, "clatps_ computes cnorm(2)");
    }
}

int main(void) {
    srand(42);
    test_clatps_basic();
    print_test_summary("clatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
