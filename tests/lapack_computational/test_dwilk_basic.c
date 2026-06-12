/* Deterministic tests for dwilk_. */
#include "../test_common.h"

extern void dwilk_(char *side, char *uvs, int *m, int *n, double *c, double *v, double *pivot, int *info);

static void test_dwilk_basic(void) {
    TEST_SUITE("dwilk_ basic");

    TEST_CASE("Rejects invalid side and dimensions");
    {
        char side = 'N';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = 0;
        double c[4] = {4.0, 2.0, 1.0, 3.0};
        double v[4] = {0.0};
        double pivot[1] = {0.0};

        dwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -1, "dwilk_ rejects invalid side");

        side = 'L';
        m = 1;
        info = 0;
        dwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -3, "dwilk_ rejects m < 2");

        m = 2;
        n = 0;
        info = 0;
        dwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -4, "dwilk_ rejects n < 1");
    }

    TEST_CASE("Computes Wilkinson shift from trailing 2x2 block");
    {
        char side = 'L';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = -1;
        double c[4] = {4.0, 2.0, 1.0, 3.0};
        double v[4] = {0.0};
        double pivot[1] = {0.0};

        dwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, 0, "dwilk_ accepts a valid 2x2 block");
        ASSERT_EQ_DBL(pivot[0], 2.0, 1.0e-12, "dwilk_ chooses the eigenvalue nearest the trailing diagonal");
    }
}

int main(void) {
    test_dwilk_basic();
    print_test_summary("dwilk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
