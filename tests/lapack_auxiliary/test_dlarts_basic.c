/* Tests for dlarts_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlarts_(int *m, int *n, int *ks, double *d, double *e, double *a, int *lda, double *c, double *s);

static void test_dlarts_basic(void) {
    TEST_SUITE("dlarts_ basic");

    TEST_CASE("Applies the current Givens update to d and e");
    {
        int m = 3;
        int n = 3;
        int ks = 0;
        int lda = 1;
        double c = 0.0;
        double s = 1.0;
        double d[3] = {1.0, 2.0, 5.0};
        double e[3] = {3.0, 4.0, 6.0};
        double a[1] = {0.0};

        dlarts_(&m, &n, &ks, d, e, a, &lda, &c, &s);

        ASSERT_EQ_DBL(d[0], 3.0, 0.0, "dlarts d0 rotated from e0");
        ASSERT_EQ_DBL(d[1], 4.0, 0.0, "dlarts d1 rotated from e1");
        ASSERT_EQ_DBL(d[2], 5.0, 0.0, "dlarts d2 unchanged");
        ASSERT_EQ_DBL(e[0], -1.0, 0.0, "dlarts e0 rotated from d0");
        ASSERT_EQ_DBL(e[1], -2.0, 0.0, "dlarts e1 rotated from d1");
        ASSERT_EQ_DBL(e[2], 6.0, 0.0, "dlarts e2 unchanged");
    }

    TEST_CASE("Nonpositive dimensions leave d and e unchanged");
    {
        int m = 0;
        int n = 3;
        int ks = 0;
        int lda = 1;
        double c = 0.6;
        double s = 0.8;
        double d[2] = {7.0, 8.0};
        double e[2] = {9.0, 10.0};
        double a[1] = {0.0};

        dlarts_(&m, &n, &ks, d, e, a, &lda, &c, &s);

        ASSERT_EQ_DBL(d[0], 7.0, 0.0, "dlarts quick return d0");
        ASSERT_EQ_DBL(d[1], 8.0, 0.0, "dlarts quick return d1");
        ASSERT_EQ_DBL(e[0], 9.0, 0.0, "dlarts quick return e0");
        ASSERT_EQ_DBL(e[1], 10.0, 0.0, "dlarts quick return e1");
    }
}

int main(void) {
    srand(42);
    test_dlarts_basic();
    print_test_summary("dlarts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
