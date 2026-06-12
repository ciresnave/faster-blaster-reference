/* Test for dyequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dyequ_(const char *uplo, const int *n, const double *A, const int *lda, double *s, double *scond, double *amax, int *info);

static void test_dyequ_basic(void) {
    TEST_SUITE("dyequ_ basic");

    TEST_CASE("n=0 sets unit condition estimate and zero maximum");
    {
        char uplo = 'U';
        int n = 0;
        double a[1] = {1.0};
        int lda = 0;
        double s[1] = {7.0};
        double scond = -1.0;
        double amax = -1.0;
        int info = -1;

        dyequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dyequ_ n=0 info");
        ASSERT_EQ_DBL(1.0, scond, 0.0, "dyequ_ n=0 scond");
        ASSERT_EQ_DBL(0.0, amax, 0.0, "dyequ_ n=0 amax");
        ASSERT_EQ_DBL(7.0, s[0], 0.0, "dyequ_ n=0 preserves s");
    }

    TEST_CASE("all-zero matrix leaves scales at zero and reports unit condition");
    {
        char uplo = 'L';
        int n = 2;
        double a[4] = {0.0, 0.0, 0.0, 0.0};
        int lda = 2;
        double s[2] = {-1.0, -1.0};
        double scond = -1.0;
        double amax = -1.0;
        int info = -1;

        dyequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dyequ_ zero-matrix info");
        ASSERT_EQ_DBL(0.0, s[0], 0.0, "dyequ_ zero-matrix s[0]");
        ASSERT_EQ_DBL(0.0, s[1], 0.0, "dyequ_ zero-matrix s[1]");
        ASSERT_EQ_DBL(1.0, scond, 0.0, "dyequ_ zero-matrix scond");
        ASSERT_EQ_DBL(0.0, amax, 0.0, "dyequ_ zero-matrix amax");
    }

    TEST_CASE("upper-triangle scan ignores lower garbage and computes reciprocal root scales");
    {
        char uplo = 'U';
        int n = 2;
        double a[4] = {4.0, 123.0, 9.0, 16.0};
        int lda = 2;
        double s[2] = {0.0, 0.0};
        double scond = -1.0;
        double amax = -1.0;
        int info = -1;

        dyequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dyequ_ upper info");
        ASSERT_EQ_DBL(0.5, s[0], 1.0e-12, "dyequ_ upper s[0]");
        ASSERT_EQ_DBL(0.25, s[1], 1.0e-12, "dyequ_ upper s[1]");
        ASSERT_EQ_DBL(0.25, scond, 1.0e-12, "dyequ_ upper scond");
        ASSERT_EQ_DBL(16.0, amax, 0.0, "dyequ_ upper amax");
    }

    TEST_CASE("lower-triangle scan ignores upper garbage and computes reciprocal root scales");
    {
        char uplo = 'L';
        int n = 2;
        double a[4] = {4.0, 9.0, 123.0, 16.0};
        int lda = 2;
        double s[2] = {0.0, 0.0};
        double scond = -1.0;
        double amax = -1.0;
        int info = -1;

        dyequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dyequ_ lower info");
        ASSERT_EQ_DBL(1.0 / 3.0, s[0], 1.0e-12, "dyequ_ lower s[0]");
        ASSERT_EQ_DBL(0.25, s[1], 1.0e-12, "dyequ_ lower s[1]");
        ASSERT_EQ_DBL(9.0 / 16.0, scond, 1.0e-12, "dyequ_ lower scond");
        ASSERT_EQ_DBL(16.0, amax, 0.0, "dyequ_ lower amax");
    }
}

int main(void) {
    srand(42);
    test_dyequ_basic();
    print_test_summary("dyequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
