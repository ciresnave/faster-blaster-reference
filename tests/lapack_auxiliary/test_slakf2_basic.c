/* Tests for slakf2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slakf2_(int *m, int *n, float *a, int *lda, float *b, float *d, float *e, float *z, int *ldz);

static void test_slakf2_basic(void) {
    TEST_SUITE("slakf2_ basic");

    TEST_CASE("m=1 n=2 forms diagonal kron blocks and transposed negative couplings");
    {
        int m = 1;
        int n = 2;
        int lda = 2;
        int ldz = 4;
        float a[2] = {2.0F, 0.0F};
        float b[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float d[2] = {5.0F, 0.0F};
        float e[4] = {6.0F, 7.0F, 8.0F, 9.0F};
        float z[16] = {0.0F};
        const float expected[16] = {
            2.0F, 0.0F, 5.0F, 0.0F, 0.0F, 2.0F, 0.0F, 5.0F, -1.0F, -3.0F, -6.0F, -8.0F, -2.0F, -4.0F, -7.0F, -9.0F,
        };

        slakf2_(&m, &n, a, &lda, b, d, e, z, &ldz);

        for (int col = 0; col < 4; col++) {
            for (int row = 0; row < 4; row++) {
                ASSERT_EQ_FLT(z[row + col * ldz], expected[row + col * 4], 0.0F, "slakf2 m1n2 entry");
            }
        }
    }

    TEST_CASE("m=2 n=1 copies A and D blocks and scales identity by B and E");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int ldz = 4;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float b[2] = {9.0F, 0.0F};
        float d[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float e[2] = {10.0F, 0.0F};
        float z[16] = {0.0F};
        const float expected[16] = {
            1.0F, 2.0F, 5.0F, 6.0F, 3.0F, 4.0F, 7.0F, 8.0F, -9.0F, 0.0F, -10.0F, 0.0F, 0.0F, -9.0F, 0.0F, -10.0F,
        };

        slakf2_(&m, &n, a, &lda, b, d, e, z, &ldz);

        for (int col = 0; col < 4; col++) {
            for (int row = 0; row < 4; row++) {
                ASSERT_EQ_FLT(z[row + col * ldz], expected[row + col * 4], 0.0F, "slakf2 m2n1 entry");
            }
        }
    }
}

int main(void) {
    srand(42);
    test_slakf2_basic();
    print_test_summary("slakf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
