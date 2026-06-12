/* Deterministic tests for zlatps_. */
#include "../test_common.h"

extern void zlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap, double _Complex *x,
                    double *scale, double *cnorm, int *info);

static void assert_zlatps_close(double _Complex actual, double _Complex expected, double tolerance,
                                const char *message) {
    ASSERT_TRUE(cabs(actual - expected) <= tolerance, message);
}

static void test_zlatps_basic(void) {
    TEST_SUITE("zlatps_ basic");

    TEST_CASE("Solves a conjugate-transposed upper complex packed system");
    {
        char uplo = 'U';
        char trans = 'C';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        double _Complex ap[3] = {cset(2.0, 0.0), cset(1.0, -2.0), cset(3.0, 1.0)};
        double _Complex x[2] = {cset(2.0, -2.0), cset(9.0, -1.0)};
        double scale = 0.0;
        double cnorm[2] = {0.0, 0.0};
        int info = 0;

        zlatps_(&uplo, &trans, &diag, &normin, &n, ap, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "zlatps_ succeeds for a conjugate-transposed packed solve");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "zlatps_ leaves scale unchanged");
        assert_zlatps_close(x[0], cset(1.0, -1.0), 1.0e-12, "zlatps_ computes x(1)");
        assert_zlatps_close(x[1], cset(2.0, 0.0), 1.0e-12, "zlatps_ computes x(2)");
        ASSERT_EQ_DBL(cnorm[0], 0.0, 0.0, "zlatps_ computes cnorm(1)");
        ASSERT_EQ_DBL(cnorm[1], 3.0, 0.0, "zlatps_ computes abs1 cnorm(2)");
    }
}

int main(void) {
    srand(42);
    test_zlatps_basic();
    print_test_summary("zlatps_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
