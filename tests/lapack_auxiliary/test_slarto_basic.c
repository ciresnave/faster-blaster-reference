/* Tests for slarto_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarto_(int *dir, int *m, int *n, float *a, int *lda, float *c, float *s);

static void test_slarto_basic(void) {
    TEST_SUITE("slarto_ basic");

    TEST_CASE("dir=0 applies the rotation to adjacent rows in each column");
    {
        int dir = 0;
        int m = 2;
        int n = 2;
        int lda = 2;
        float c = 0.0F;
        float s = 1.0F;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slarto_(&dir, &m, &n, a, &lda, &c, &s);

        ASSERT_EQ_FLT(a[0], 2.0F, 0.0F, "slarto row rotation col0 row0");
        ASSERT_EQ_FLT(a[1], -1.0F, 0.0F, "slarto row rotation col0 row1");
        ASSERT_EQ_FLT(a[2], 4.0F, 0.0F, "slarto row rotation col1 row0");
        ASSERT_EQ_FLT(a[3], -3.0F, 0.0F, "slarto row rotation col1 row1");
    }

    TEST_CASE("nonzero dir applies the rotation to adjacent columns in each row");
    {
        int dir = 1;
        int m = 2;
        int n = 2;
        int lda = 2;
        float c = 0.0F;
        float s = 1.0F;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slarto_(&dir, &m, &n, a, &lda, &c, &s);

        ASSERT_EQ_FLT(a[0], 3.0F, 0.0F, "slarto column rotation col0 row0");
        ASSERT_EQ_FLT(a[1], 4.0F, 0.0F, "slarto column rotation col0 row1");
        ASSERT_EQ_FLT(a[2], -1.0F, 0.0F, "slarto column rotation col1 row0");
        ASSERT_EQ_FLT(a[3], -2.0F, 0.0F, "slarto column rotation col1 row1");
    }

    TEST_CASE("nonpositive dimensions leave the matrix unchanged");
    {
        int dir = 0;
        int m = 0;
        int n = 2;
        int lda = 1;
        float c = 0.6F;
        float s = 0.8F;
        float a[2] = {5.0F, 6.0F};

        slarto_(&dir, &m, &n, a, &lda, &c, &s);

        ASSERT_EQ_FLT(a[0], 5.0F, 0.0F, "slarto quick return a0");
        ASSERT_EQ_FLT(a[1], 6.0F, 0.0F, "slarto quick return a1");
    }
}

int main(void) {
    srand(42);
    test_slarto_basic();
    print_test_summary("slarto_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
