/* Deterministic tests for dlatps_. */
#include "../test_common.h"

extern void dlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale,
                    double *cnorm, int *info);

static void test_dlatps_basic(void) {
    TEST_SUITE("dlatps_ basic");

    TEST_CASE("Solves a lower packed triangular system and computes cnorm");
    {
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 3;
        double ap[6] = {2.0, 1.0, 0.0, 3.0, -1.0, 4.0};
        double x[3] = {2.0, 7.0, 10.0};
        double scale = 0.0;
        double cnorm[3] = {0.0, 0.0, 0.0};
        int info = 0;

        dlatps_(&uplo, &trans, &diag, &normin, &n, ap, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "dlatps_ succeeds for a lower packed solve");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "dlatps_ leaves scale unchanged for a well-scaled packed solve");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dlatps_ computes x(1)");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dlatps_ computes x(2)");
        ASSERT_EQ_DBL(x[2], 3.0, 1.0e-12, "dlatps_ computes x(3)");
        ASSERT_EQ_DBL(cnorm[0], 1.0, 0.0, "dlatps_ computes cnorm for column 1");
        ASSERT_EQ_DBL(cnorm[1], 1.0, 0.0, "dlatps_ computes cnorm for column 2");
        ASSERT_EQ_DBL(cnorm[2], 0.0, 0.0, "dlatps_ computes cnorm for column 3");
    }
}

int main(void) {
    srand(42);
    test_dlatps_basic();
    print_test_summary("dlatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
