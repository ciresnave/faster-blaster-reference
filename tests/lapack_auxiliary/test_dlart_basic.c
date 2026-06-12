/* Tests for dlart_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlart_(int *m, int *n, double *c, double *s, double *a, int *lda);

static void test_dlart_basic(void) {
    TEST_SUITE("dlart_ basic");

    TEST_CASE("Rotates the first active column against column n");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        double c = 0.0;
        double s = 1.0;
        double a[4] = {1.0, 2.0, 3.0, 4.0};

        dlart_(&m, &n, &c, &s, a, &lda);

        ASSERT_EQ_DBL(a[0], 3.0, 0.0, "dlart rotated col0 row0");
        ASSERT_EQ_DBL(a[1], 4.0, 0.0, "dlart rotated col0 row1");
        ASSERT_EQ_DBL(a[2], -1.0, 0.0, "dlart rotated partner col row0");
        ASSERT_EQ_DBL(a[3], -2.0, 0.0, "dlart rotated partner col row1");
    }

    TEST_CASE("Nonpositive dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 1;
        int lda = 1;
        double c = 0.6;
        double s = 0.8;
        double a[2] = {5.0, 6.0};

        dlart_(&m, &n, &c, &s, a, &lda);

        ASSERT_EQ_DBL(a[0], 5.0, 0.0, "dlart quick return a0");
        ASSERT_EQ_DBL(a[1], 6.0, 0.0, "dlart quick return a1");
    }
}

int main(void) {
    srand(42);
    test_dlart_basic();
    print_test_summary("dlart_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
