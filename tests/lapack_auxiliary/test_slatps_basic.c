/* Deterministic tests for slatps_. */
#include "../test_common.h"

extern void slatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale,
                    float *cnorm, int *info);

static void test_slatps_basic(void) {
    TEST_SUITE("slatps_ basic");

    TEST_CASE("Solves an upper packed triangular system and computes cnorm");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 3;
        float ap[6] = {2.0F, 1.0F, 3.0F, 0.0F, -1.0F, 4.0F};
        float x[3] = {5.0F, 5.0F, 8.0F};
        float scale = 0.0F;
        float cnorm[3] = {0.0F, 0.0F, 0.0F};
        int info = 0;

        slatps_(&uplo, &trans, &diag, &normin, &n, ap, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "slatps_ succeeds for an upper packed solve");
        ASSERT_EQ_FLT(scale, 1.0F, 0.0F, "slatps_ leaves scale unchanged for a well-scaled packed solve");
        ASSERT_EQ_FLT(x[0], 4.0F / 3.0F, 1.0e-6F, "slatps_ computes x(1)");
        ASSERT_EQ_FLT(x[1], 7.0F / 3.0F, 1.0e-6F, "slatps_ computes x(2)");
        ASSERT_EQ_FLT(x[2], 2.0F, 1.0e-6F, "slatps_ computes x(3)");
        ASSERT_EQ_FLT(cnorm[0], 0.0F, 0.0F, "slatps_ computes cnorm for column 1");
        ASSERT_EQ_FLT(cnorm[1], 1.0F, 0.0F, "slatps_ computes cnorm for column 2");
        ASSERT_EQ_FLT(cnorm[2], 1.0F, 0.0F, "slatps_ computes cnorm for column 3");
    }
}

int main(void) {
    srand(42);
    test_slatps_basic();
    print_test_summary("slatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
