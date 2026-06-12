/* Deterministic tests for dlatrs_. */
#include "../test_common.h"

extern void dlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x,
                    double *scale, double *cnorm, int *info);

static void test_dlatrs_basic(void) {
    TEST_SUITE("dlatrs_ basic");

    TEST_CASE("Solves a transposed unit lower system using caller cnorm");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'U';
        char normin = 'Y';
        int n = 3;
        int lda = 3;
        double a[9] = {1.0, 2.0, -1.0, 0.0, 1.0, 3.0, 0.0, 0.0, 1.0};
        double x[3] = {6.0, -1.0, -1.0};
        double scale = 0.0;
        double cnorm[3] = {3.0, 3.0, 0.0};
        int info = 0;

        dlatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "dlatrs_ succeeds for a transposed unit lower solve");
        ASSERT_EQ_DBL(scale, 1.0, 0.0, "dlatrs_ leaves scale unchanged for the unit solve");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dlatrs_ computes x(1)");
        ASSERT_EQ_DBL(x[1], 2.0, 1.0e-12, "dlatrs_ computes x(2)");
        ASSERT_EQ_DBL(x[2], -1.0, 1.0e-12, "dlatrs_ computes x(3)");
        ASSERT_EQ_DBL(cnorm[0], 3.0, 0.0, "dlatrs_ preserves supplied cnorm(1)");
        ASSERT_EQ_DBL(cnorm[1], 3.0, 0.0, "dlatrs_ preserves supplied cnorm(2)");
        ASSERT_EQ_DBL(cnorm[2], 0.0, 0.0, "dlatrs_ preserves supplied cnorm(3)");
    }

    TEST_CASE("Detects a singular diagonal through scale zero");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        char normin = 'N';
        int n = 2;
        int lda = 2;
        double a[4] = {0.0, 0.0, 1.0, 2.0};
        double x[2] = {1.0, 2.0};
        double scale = 1.0;
        double cnorm[2] = {0.0, 0.0};
        int info = 0;

        dlatrs_(&uplo, &trans, &diag, &normin, &n, a, &lda, x, &scale, cnorm, &info);

        ASSERT_EQ_INT(0, info, "dlatrs_ returns through the singular fallback without parameter errors");
        ASSERT_EQ_DBL(scale, 0.0, 0.0, "dlatrs_ reports a singular solve with zero scale");
        ASSERT_EQ_DBL(x[0], 1.0, 0.0, "dlatrs_ returns the singular basis vector in x(1)");
        ASSERT_EQ_DBL(x[1], 0.0, 0.0, "dlatrs_ clears the remaining components after singular detection");
    }
}

int main(void) {
    srand(42);
    test_dlatrs_basic();
    print_test_summary("dlatrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
