/* Deterministic tests for dcycl_. */
#include "../test_common.h"

extern void dcycl_(int *m, int *n, double *a, int *lda, int *shift, int *info);

static void test_dcycl_basic(void) {
    TEST_SUITE("dcycl_ basic");

    TEST_CASE("Rejects invalid dimensions and lda");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int shift = 0;
        int info = 0;
        double a[2] = {1.0, 2.0};

        dcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -1, "dcycl_ rejects negative m");

        m = 2;
        n = -1;
        info = 0;
        dcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -2, "dcycl_ rejects negative n");

        n = 1;
        lda = 1;
        info = 0;
        dcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -4, "dcycl_ rejects lda < m");
    }

    TEST_CASE("Rotates a 2x1 column by the requested shift");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int shift = 1;
        int info = -1;
        double a[2] = {1.0, 2.0};

        dcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, 0, "dcycl_ accepts a valid 2x1 input");
        ASSERT_EQ_DBL(a[0], 2.0, 1.0e-12, "dcycl_ rotates the first entry");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0e-12, "dcycl_ rotates the second entry");
    }
}

int main(void) {
    test_dcycl_basic();
    print_test_summary("dcycl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
