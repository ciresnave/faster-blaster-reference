/* Tests for slart_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slart_(int *m, int *n, float *c, float *s, float *a, int *lda);

static void test_slart_basic(void) {
    TEST_SUITE("slart_ basic");

    TEST_CASE("Rotates the first active column against column n");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        float c = 0.0F;
        float s = 1.0F;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slart_(&m, &n, &c, &s, a, &lda);

        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "slart rotated col0 row0");
        ASSERT_EQ_FLT(a[1], 4.0F, 0.0F, "slart rotated col0 row1");
        ASSERT_EQ_FLT(a[2], -1.0F, 0.0F, "slart rotated partner col row0");
        ASSERT_EQ_FLT(a[3], -2.0F, 0.0F, "slart rotated partner col row1");
    }

    TEST_CASE("Nonpositive dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 1;
        int lda = 1;
        float c = 0.6F;
        float s = 0.8F;
        float a[2] = {5.0F, 6.0F};

        slart_(&m, &n, &c, &s, a, &lda);

        ASSERT_EQ_FLT(a[0], 5.0F, 0.0F, "slart quick return a0");
        ASSERT_EQ_FLT(a[1], 6.0F, 0.0F, "slart quick return a1");
    }
}

int main(void) {
    srand(42);
    test_slart_basic();
    print_test_summary("slart_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
