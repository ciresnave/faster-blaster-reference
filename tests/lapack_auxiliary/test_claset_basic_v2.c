/* Additional deterministic tests for claset_. */
#include "../test_common.h"

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern void claset_(char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta, float _Complex *a,
                    int *lda);

static void test_claset_upper_subset_nonunit_layout(void) {
    TEST_SUITE("claset_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout updates only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        float _Complex alpha = FC(1.0F, 2.0F);
        float _Complex beta = FC(9.0F, -3.0F);
        float _Complex a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = FC(-1.0F, 0.5F);
        }

        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(crealf(a[0]), 9.0F, 1.0e-6F, "claset_ writes the upper subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(a[0]), -3.0F, 1.0e-6F, "claset_ writes the upper subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(a[5]), 1.0F, 1.0e-6F, "claset_ writes the first upper subset real entry");
        ASSERT_EQ_FLT(cimagf(a[5]), 2.0F, 1.0e-6F, "claset_ writes the first upper subset imaginary entry");
        ASSERT_EQ_FLT(crealf(a[17]), 1.0F, 1.0e-6F, "claset_ writes the final upper subset real entry");
        ASSERT_EQ_FLT(cimagf(a[17]), 2.0F, 1.0e-6F, "claset_ writes the final upper subset imaginary entry");
        ASSERT_EQ_FLT(crealf(a[1]), -1.0F, 1.0e-6F, "claset_ preserves lower subset real entries in upper mode");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.5F, 1.0e-6F, "claset_ preserves lower subset imaginary entries in upper mode");
        ASSERT_EQ_FLT(crealf(a[19]), -1.0F, 1.0e-6F, "claset_ preserves upper subset padding real entries");
        ASSERT_EQ_FLT(cimagf(a[19]), 0.5F, 1.0e-6F, "claset_ preserves upper subset padding imaginary entries");
    }
}

static void test_claset_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout updates only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        float _Complex alpha = FC(3.0F, -2.0F);
        float _Complex beta = FC(7.0F, 1.0F);
        float _Complex a[18];

        for (int index = 0; index < 18; ++index) {
            a[index] = FC(-1.0F, 0.25F);
        }

        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(crealf(a[0]), 7.0F, 1.0e-6F, "claset_ writes the lower subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(a[0]), 1.0F, 1.0e-6F, "claset_ writes the lower subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(a[1]), 3.0F, 1.0e-6F, "claset_ writes the first lower subset real entry");
        ASSERT_EQ_FLT(cimagf(a[1]), -2.0F, 1.0e-6F, "claset_ writes the first lower subset imaginary entry");
        ASSERT_EQ_FLT(crealf(a[15]), 3.0F, 1.0e-6F, "claset_ writes the final lower subset real entry");
        ASSERT_EQ_FLT(cimagf(a[15]), -2.0F, 1.0e-6F, "claset_ writes the final lower subset imaginary entry");
        ASSERT_EQ_FLT(crealf(a[6]), -1.0F, 1.0e-6F, "claset_ preserves upper subset real entries in lower mode");
        ASSERT_EQ_FLT(cimagf(a[6]), 0.25F, 1.0e-6F, "claset_ preserves upper subset imaginary entries in lower mode");
        ASSERT_EQ_FLT(crealf(a[17]), -1.0F, 1.0e-6F, "claset_ preserves lower subset padding real entries");
        ASSERT_EQ_FLT(cimagf(a[17]), 0.25F, 1.0e-6F, "claset_ preserves lower subset padding imaginary entries");
    }
}

static void test_claset_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by writing the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        float _Complex alpha = FC(2.0F, -1.0F);
        float _Complex beta = FC(7.0F, 5.0F);
        float _Complex a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = FC(33.0F, 6.0F);
        }

        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(crealf(a[0]), 7.0F, 1.0e-6F, "claset_ writes the invalid full subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(a[0]), 5.0F, 1.0e-6F, "claset_ writes the invalid full subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(a[1]), 2.0F, 1.0e-6F, "claset_ writes the invalid full subset lower real entry");
        ASSERT_EQ_FLT(cimagf(a[1]), -1.0F, 1.0e-6F, "claset_ writes the invalid full subset lower imaginary entry");
        ASSERT_EQ_FLT(crealf(a[5]), 2.0F, 1.0e-6F, "claset_ writes the invalid full subset upper real entry");
        ASSERT_EQ_FLT(cimagf(a[5]), -1.0F, 1.0e-6F, "claset_ writes the invalid full subset upper imaginary entry");
        ASSERT_EQ_FLT(crealf(a[19]), 33.0F, 1.0e-6F, "claset_ preserves invalid subset padding real entries");
        ASSERT_EQ_FLT(cimagf(a[19]), 6.0F, 1.0e-6F, "claset_ preserves invalid subset padding imaginary entries");
    }
}

static void test_claset_full_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase a writes the full active subset in a non-unit stride layout");
    {
        char uplo = 'a';
        int m = 2;
        int n = 4;
        int lda = 5;
        float _Complex alpha = FC(2.5F, 4.0F);
        float _Complex beta = FC(-6.0F, 3.0F);
        float _Complex a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = FC(-8.0F, 1.0F);
        }

        claset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_FLT(crealf(a[0]), -6.0F, 1.0e-6F, "claset_ writes the first full subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(a[0]), 3.0F, 1.0e-6F, "claset_ writes the first full subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(a[1]), 2.5F, 1.0e-6F, "claset_ writes the full subset lower real entry");
        ASSERT_EQ_FLT(cimagf(a[1]), 4.0F, 1.0e-6F, "claset_ writes the full subset lower imaginary entry");
        ASSERT_EQ_FLT(crealf(a[16]), 2.5F, 1.0e-6F, "claset_ writes the trailing full subset real entry");
        ASSERT_EQ_FLT(cimagf(a[16]), 4.0F, 1.0e-6F, "claset_ writes the trailing full subset imaginary entry");
        ASSERT_EQ_FLT(crealf(a[19]), -8.0F, 1.0e-6F, "claset_ preserves full subset padding real entries");
        ASSERT_EQ_FLT(cimagf(a[19]), 1.0F, 1.0e-6F, "claset_ preserves full subset padding imaginary entries");
    }
}

int main(void) {
    test_claset_upper_subset_nonunit_layout();
    test_claset_lower_subset_nonunit_layout();
    test_claset_detects_invalid_uplo_nonunit_layout();
    test_claset_full_subset_nonunit_layout();
    print_test_summary("claset_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}