/* Deterministic tests for scycl_. */
#include "../test_common.h"

extern void scycl_(int *m, int *n, float *a, int *lda, int *shift, int *info);

static void test_scycl_basic(void) {
    TEST_SUITE("scycl_ basic");

    TEST_CASE("Rejects invalid dimensions and lda");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int shift = 0;
        int info = 0;
        float a[2] = {1.0F, 2.0F};

        scycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -1, "scycl_ rejects negative m");

        m = 2;
        n = -1;
        info = 0;
        scycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -2, "scycl_ rejects negative n");

        n = 1;
        lda = 1;
        info = 0;
        scycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -4, "scycl_ rejects lda < m");
    }

    TEST_CASE("Rotates a 2x1 column by the requested shift");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int shift = 1;
        int info = -1;
        float a[2] = {1.0F, 2.0F};

        scycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, 0, "scycl_ accepts a valid 2x1 input");
        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-6F, "scycl_ rotates the first entry");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0e-6F, "scycl_ rotates the second entry");
    }
}

int main(void) {
    test_scycl_basic();
    print_test_summary("scycl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
