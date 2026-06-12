/* Deterministic tests for zlatrs_. */
#include "../test_common.h"

extern void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                    double _Complex *x, double *scale, double *cnorm, int *info);

static void assert_zlatrs_close(double _Complex actual, double _Complex expected, double tolerance,
                                const char *message) {
    ASSERT_TRUE(cabs(actual - expected) <= tolerance, message);
}

static void test_zlatrs_basic(void) {
    TEST_SUITE("zlatrs_ basic");

    TEST_CASE("Solves a conjugate-transposed upper complex system");
    {
        char uplo = 'U';
        char trans = 'C';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {cset(2.0, 0.0), cset(0.0, 0.0), cset(1.0, -2.0), cset(3.0, 1.0)};
        double _Complex x[2] = {cset(2.0, -2.0), cset(9.0, -1.0)};
        double scale = 0.0;
        double cnorm[2] = {0.0, 0.0};
        int info = 0;

        zlatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "zlatrs_ succeeds for a conjugate-transposed upper solve");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "zlatrs_ leaves the conjugate solve scale unchanged");
        assert_zlatrs_close(x[0], cset(1.0, -1.0), 1.0e-12, "zlatrs_ computes x(1)");
        assert_zlatrs_close(x[1], cset(2.0, 0.0), 1.0e-12, "zlatrs_ computes x(2)");
        ASSERT_EQ_DBL(cnorm[0], 0.0, 0.0, "zlatrs_ computes complex cnorm(1)");
        ASSERT_EQ_DBL(cnorm[1], 3.0, 0.0, "zlatrs_ computes complex cnorm(2) with abs1");
    }
}

int main(void) {
    srand(42);
    test_zlatrs_basic();
    print_test_summary("zlatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
