/* Deterministic tests for swilk_. */
#include "../test_common.h"

extern void swilk_(char *side, char *uvs, int *m, int *n, float *c, float *v, float *pivot, int *info);

static void test_swilk_basic(void) {
    TEST_SUITE("swilk_ basic");

    TEST_CASE("Rejects invalid side and dimensions");
    {
        char side = 'N';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = 0;
        float c[4] = {4.0F, 2.0F, 1.0F, 3.0F};
        float v[4] = {0.0F};
        float pivot[1] = {0.0F};

        swilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -1, "swilk_ rejects invalid side");

        side = 'L';
        m = 1;
        info = 0;
        swilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -3, "swilk_ rejects m < 2");

        m = 2;
        n = 0;
        info = 0;
        swilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -4, "swilk_ rejects n < 1");
    }

    TEST_CASE("Computes Wilkinson shift from trailing 2x2 block");
    {
        char side = 'L';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = -1;
        float c[4] = {4.0F, 2.0F, 1.0F, 3.0F};
        float v[4] = {0.0F};
        float pivot[1] = {0.0F};

        swilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, 0, "swilk_ accepts a valid 2x2 block");
        ASSERT_EQ_FLT(pivot[0], 2.0F, 1.0e-6F, "swilk_ chooses the eigenvalue nearest the trailing diagonal");
    }
}

int main(void) {
    test_swilk_basic();
    print_test_summary("swilk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
