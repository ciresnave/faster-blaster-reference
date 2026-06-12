/* Deterministic tests for dlatbs_. */
#include "../test_common.h"

extern void dlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double *ab, int *ldab,
                    double *x, double *scale, double *cnorm, int *info);

static void test_dlatbs_basic(void) {
    TEST_SUITE("dlatbs_ basic");

    TEST_CASE("Solves a transposed unit lower band system using caller cnorm");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'U';
        char normin = 'Y';
        int n = 3;
        int kd = 2;
        int ldab = 3;
        double ab[9] = {1.0, 2.0, -1.0, 1.0, 3.0, 0.0, 1.0, 0.0, 0.0};
        double x[3] = {6.0, -1.0, -1.0};
        double scale = 0.0;
        double cnorm[3] = {3.0, 3.0, 0.0};
        int info = 0;

        dlatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "dlatbs_ succeeds for a transposed unit lower band solve");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "dlatbs_ leaves scale unchanged for the unit band solve");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dlatbs_ computes x(1)");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dlatbs_ computes x(2)");
        ASSERT_EQ_DBL(x[2], -1.0, 1.0e-12, "dlatbs_ computes x(3)");
        ASSERT_EQ_DBL(cnorm[0], 3.0, 0.0, "dlatbs_ preserves supplied cnorm(1)");
        ASSERT_EQ_DBL(cnorm[1], 3.0, 0.0, "dlatbs_ preserves supplied cnorm(2)");
        ASSERT_EQ_DBL(cnorm[2], 0.0, 0.0, "dlatbs_ preserves supplied cnorm(3)");
    }
}

int main(void) {
    srand(42);
    test_dlatbs_basic();
    print_test_summary("dlatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
