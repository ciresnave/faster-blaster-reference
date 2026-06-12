/* Tests for dlarto_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarto_(int *dir, int *m, int *n, double *a, int *lda, double *c, double *s);

static void test_dlarto_basic(void) {
    TEST_SUITE("dlarto_ basic");

    TEST_CASE("dir=0 applies the rotation to adjacent rows in each column");
    {
        int dir = 0;
        int m = 2;
        int n = 2;
        int lda = 2;
        double c = 0.0;
        double s = 1.0;
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dlarto_(&dir, &m, &n, a, &lda, &c, &s);

        ASSERT_EQ_DBL(a[0], 2.0, 0.0, "dlarto row rotation col0 row0");
        ASSERT_EQ_DBL(a[1], -1.0, 0.0, "dlarto row rotation col0 row1");
        ASSERT_EQ_DBL(a[2], 4.0, 0.0, "dlarto row rotation col1 row0");
        ASSERT_EQ_DBL(a[3], -3.0, 0.0, "dlarto row rotation col1 row1");
    }

    TEST_CASE("nonzero dir applies the rotation to adjacent columns in each row");
    {
        int dir = 1;
        int m = 2;
        int n = 2;
        int lda = 2;
        double c = 0.0;
        double s = 1.0;
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dlarto_(&dir, &m, &n, a, &lda, &c, &s);

        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dlarto column rotation col0 row0");
        ASSERT_EQ_DBL(a[1], 4.0, 0.0, "dlarto column rotation col0 row1");
        ASSERT_EQ_DBL(a[2], -1.0, 0.0, "dlarto column rotation col1 row0");
        ASSERT_EQ_DBL(a[3], -2.0, 0.0, "dlarto column rotation col1 row1");
    }

    TEST_CASE("nonpositive dimensions leave the matrix unchanged");
    {
        int dir = 0;
        int m = 0;
        int n = 2;
        int lda = 1;
        double c = 0.6;
        double s = 0.8;
        double a[2] = {5.0, 6.0};

        dlarto_(&dir, &m, &n, a, &lda, &c, &s);

        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "dlarto quick return a0");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "dlarto quick return a1");
    }
}

int main(void) {
    srand(42);
    test_dlarto_basic();
    print_test_summary("dlarto_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
