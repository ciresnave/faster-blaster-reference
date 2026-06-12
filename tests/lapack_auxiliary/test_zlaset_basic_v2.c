/* Additional deterministic tests for zlaset_. */
#include "../test_common.h"

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a,
                    int *lda);

static void test_zlaset_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlaset_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout updates only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        double _Complex alpha = ZC(1.0, 2.0);
        double _Complex beta = ZC(9.0, -3.0);
        double _Complex a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = ZC(-1.0, 0.5);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 9.0, 1.0e-12, "zlaset_ writes the upper subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(a[0]), -3.0, 1.0e-12, "zlaset_ writes the upper subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(a[5]), 1.0, 1.0e-12, "zlaset_ writes the first upper subset real entry");
        ASSERT_EQ_DBL(cimag(a[5]), 2.0, 1.0e-12, "zlaset_ writes the first upper subset imaginary entry");
        ASSERT_EQ_DBL(creal(a[17]), 1.0, 1.0e-12, "zlaset_ writes the final upper subset real entry");
        ASSERT_EQ_DBL(cimag(a[17]), 2.0, 1.0e-12, "zlaset_ writes the final upper subset imaginary entry");
        ASSERT_EQ_DBL(creal(a[1]), -1.0, 1.0e-12, "zlaset_ preserves lower subset real entries in upper mode");
        ASSERT_EQ_DBL(cimag(a[1]), 0.5, 1.0e-12, "zlaset_ preserves lower subset imaginary entries in upper mode");
        ASSERT_EQ_DBL(creal(a[19]), -1.0, 1.0e-12, "zlaset_ preserves upper subset padding real entries");
        ASSERT_EQ_DBL(cimag(a[19]), 0.5, 1.0e-12, "zlaset_ preserves upper subset padding imaginary entries");
    }
}

static void test_zlaset_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout updates only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        double _Complex alpha = ZC(3.0, -2.0);
        double _Complex beta = ZC(7.0, 1.0);
        double _Complex a[18];

        for (int index = 0; index < 18; ++index) {
            a[index] = ZC(-1.0, 0.25);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 7.0, 1.0e-12, "zlaset_ writes the lower subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(a[0]), 1.0, 1.0e-12, "zlaset_ writes the lower subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(a[1]), 3.0, 1.0e-12, "zlaset_ writes the first lower subset real entry");
        ASSERT_EQ_DBL(cimag(a[1]), -2.0, 1.0e-12, "zlaset_ writes the first lower subset imaginary entry");
        ASSERT_EQ_DBL(creal(a[15]), 3.0, 1.0e-12, "zlaset_ writes the final lower subset real entry");
        ASSERT_EQ_DBL(cimag(a[15]), -2.0, 1.0e-12, "zlaset_ writes the final lower subset imaginary entry");
        ASSERT_EQ_DBL(creal(a[6]), -1.0, 1.0e-12, "zlaset_ preserves upper subset real entries in lower mode");
        ASSERT_EQ_DBL(cimag(a[6]), 0.25, 1.0e-12, "zlaset_ preserves upper subset imaginary entries in lower mode");
        ASSERT_EQ_DBL(creal(a[17]), -1.0, 1.0e-12, "zlaset_ preserves lower subset padding real entries");
        ASSERT_EQ_DBL(cimag(a[17]), 0.25, 1.0e-12, "zlaset_ preserves lower subset padding imaginary entries");
    }
}

static void test_zlaset_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by writing the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        double _Complex alpha = ZC(2.0, -1.0);
        double _Complex beta = ZC(7.0, 5.0);
        double _Complex a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = ZC(33.0, 6.0);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 7.0, 1.0e-12, "zlaset_ writes the invalid full subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(a[0]), 5.0, 1.0e-12, "zlaset_ writes the invalid full subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(a[1]), 2.0, 1.0e-12, "zlaset_ writes the invalid full subset lower real entry");
        ASSERT_EQ_DBL(cimag(a[1]), -1.0, 1.0e-12, "zlaset_ writes the invalid full subset lower imaginary entry");
        ASSERT_EQ_DBL(creal(a[5]), 2.0, 1.0e-12, "zlaset_ writes the invalid full subset upper real entry");
        ASSERT_EQ_DBL(cimag(a[5]), -1.0, 1.0e-12, "zlaset_ writes the invalid full subset upper imaginary entry");
        ASSERT_EQ_DBL(creal(a[19]), 33.0, 1.0e-12, "zlaset_ preserves invalid subset padding real entries");
        ASSERT_EQ_DBL(cimag(a[19]), 6.0, 1.0e-12, "zlaset_ preserves invalid subset padding imaginary entries");
    }
}

static void test_zlaset_full_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase a writes the full active subset in a non-unit stride layout");
    {
        char uplo = 'a';
        int m = 2;
        int n = 4;
        int lda = 5;
        double _Complex alpha = ZC(2.5, 4.0);
        double _Complex beta = ZC(-6.0, 3.0);
        double _Complex a[20];

        for (int index = 0; index < 20; ++index) {
            a[index] = ZC(-8.0, 1.0);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), -6.0, 1.0e-12, "zlaset_ writes the first full subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(a[0]), 3.0, 1.0e-12, "zlaset_ writes the first full subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(a[1]), 2.5, 1.0e-12, "zlaset_ writes the full subset lower real entry");
        ASSERT_EQ_DBL(cimag(a[1]), 4.0, 1.0e-12, "zlaset_ writes the full subset lower imaginary entry");
        ASSERT_EQ_DBL(creal(a[16]), 2.5, 1.0e-12, "zlaset_ writes the trailing full subset real entry");
        ASSERT_EQ_DBL(cimag(a[16]), 4.0, 1.0e-12, "zlaset_ writes the trailing full subset imaginary entry");
        ASSERT_EQ_DBL(creal(a[19]), -8.0, 1.0e-12, "zlaset_ preserves full subset padding real entries");
        ASSERT_EQ_DBL(cimag(a[19]), 1.0, 1.0e-12, "zlaset_ preserves full subset padding imaginary entries");
    }
}

int main(void) {
    test_zlaset_upper_subset_nonunit_layout();
    test_zlaset_lower_subset_nonunit_layout();
    test_zlaset_detects_invalid_uplo_nonunit_layout();
    test_zlaset_full_subset_nonunit_layout();
    print_test_summary("zlaset_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}