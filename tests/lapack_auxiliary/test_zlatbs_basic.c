/* Deterministic tests for zlatbs_. */
#include "../test_common.h"

extern void zlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab, int *ldab,
                    double _Complex *x, double *scale, double *cnorm, int *info);

static void assert_zlatbs_close(double _Complex actual, double _Complex expected, double tolerance,
                                const char *message) {
    ASSERT_TRUE(cabs(actual - expected) <= tolerance, message);
}

static void test_zlatbs_basic(void) {
    TEST_SUITE("zlatbs_ basic");

    TEST_CASE("Solves a conjugate-transposed upper complex band system");
    {
        char uplo = 'U';
        char trans = 'C';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double _Complex ab[4] = {cset(0.0, 0.0), cset(2.0, 0.0), cset(1.0, -2.0), cset(3.0, 1.0)};
        double _Complex x[2] = {cset(2.0, -2.0), cset(9.0, -1.0)};
        double scale = 0.0;
        double cnorm[2] = {0.0, 0.0};
        int info = 0;

        zlatbs_(&uplo, &trans, &diag, &normin, &n, &kd, ab, &ldab, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "zlatbs_ succeeds for a conjugate-transposed upper band solve");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "zlatbs_ leaves the conjugate band solve scale unchanged");
        assert_zlatbs_close(x[0], cset(1.0, -1.0), 1.0e-12, "zlatbs_ computes x(1)");
        assert_zlatbs_close(x[1], cset(2.0, 0.0), 1.0e-12, "zlatbs_ computes x(2)");
        ASSERT_EQ_DBL(cnorm[0], 0.0, 0.0, "zlatbs_ computes complex cnorm(1)");
        ASSERT_EQ_DBL(cnorm[1], 3.0, 0.0, "zlatbs_ computes complex cnorm(2)");
    }
}

int main(void) {
    srand(42);
    test_zlatbs_basic();
    print_test_summary("zlatbs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
