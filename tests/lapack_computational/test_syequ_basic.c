/* Test for syequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void syequ_(const char *uplo, const int *n, const float *A, const int *lda, float *s, float *scond, float *amax, int *info);

static void test_syequ_basic(void) {
    TEST_SUITE("syequ_ basic");

    TEST_CASE("n=0 sets unit condition estimate and zero maximum");
    {
        char uplo = 'U';
        int n = 0;
        float a[1] = {1.0F};
        int lda = 0;
        float s[1] = {7.0F};
        float scond = -1.0F;
        float amax = -1.0F;
        int info = -1;

        syequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "syequ_ n=0 info");
        ASSERT_EQ_FLT(1.0F, scond, 0.0F, "syequ_ n=0 scond");
        ASSERT_EQ_FLT(0.0F, amax, 0.0F, "syequ_ n=0 amax");
        ASSERT_EQ_FLT(7.0F, s[0], 0.0F, "syequ_ n=0 preserves s");
    }

    TEST_CASE("all-zero matrix leaves scales at zero and reports unit condition");
    {
        char uplo = 'L';
        int n = 2;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int lda = 2;
        float s[2] = {-1.0F, -1.0F};
        float scond = -1.0F;
        float amax = -1.0F;
        int info = -1;

        syequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "syequ_ zero-matrix info");
        ASSERT_EQ_FLT(0.0F, s[0], 0.0F, "syequ_ zero-matrix s[0]");
        ASSERT_EQ_FLT(0.0F, s[1], 0.0F, "syequ_ zero-matrix s[1]");
        ASSERT_EQ_FLT(1.0F, scond, 0.0F, "syequ_ zero-matrix scond");
        ASSERT_EQ_FLT(0.0F, amax, 0.0F, "syequ_ zero-matrix amax");
    }

    TEST_CASE("upper-triangle scan ignores lower garbage and computes reciprocal root scales");
    {
        char uplo = 'U';
        int n = 2;
        float a[4] = {4.0F, 123.0F, 9.0F, 16.0F};
        int lda = 2;
        float s[2] = {0.0F, 0.0F};
        float scond = -1.0F;
        float amax = -1.0F;
        int info = -1;

        syequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "syequ_ upper info");
        ASSERT_EQ_FLT(0.5F, s[0], 1.0e-6F, "syequ_ upper s[0]");
        ASSERT_EQ_FLT(0.25F, s[1], 1.0e-6F, "syequ_ upper s[1]");
        ASSERT_EQ_FLT(0.25F, scond, 1.0e-6F, "syequ_ upper scond");
        ASSERT_EQ_FLT(16.0F, amax, 0.0F, "syequ_ upper amax");
    }

    TEST_CASE("lower-triangle scan ignores upper garbage and computes reciprocal root scales");
    {
        char uplo = 'L';
        int n = 2;
        float a[4] = {4.0F, 9.0F, 123.0F, 16.0F};
        int lda = 2;
        float s[2] = {0.0F, 0.0F};
        float scond = -1.0F;
        float amax = -1.0F;
        int info = -1;

        syequ_(&uplo, &n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "syequ_ lower info");
        ASSERT_EQ_FLT(1.0F / 3.0F, s[0], 1.0e-6F, "syequ_ lower s[0]");
        ASSERT_EQ_FLT(0.25F, s[1], 1.0e-6F, "syequ_ lower s[1]");
        ASSERT_EQ_FLT(9.0F / 16.0F, scond, 1.0e-6F, "syequ_ lower scond");
        ASSERT_EQ_FLT(16.0F, amax, 0.0F, "syequ_ lower amax");
    }
}

int main(void) {
    srand(42);
    test_syequ_basic();
    print_test_summary("syequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
