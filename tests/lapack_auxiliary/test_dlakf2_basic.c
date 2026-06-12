/* Tests for dlakf2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlakf2_(int *m, int *n, double *a, int *lda, double *b, double *d, double *e, double *z, int *ldz);

static void test_dlakf2_basic(void) {
    TEST_SUITE("dlakf2_ basic");

    TEST_CASE("m=1 n=2 forms diagonal kron blocks and transposed negative couplings");
    {
        int m = 1;
        int n = 2;
        int lda = 2;
        int ldz = 4;
        double a[2] = {2.0, 0.0};
        double b[4] = {1.0, 2.0, 3.0, 4.0};
        double d[2] = {5.0, 0.0};
        double e[4] = {6.0, 7.0, 8.0, 9.0};
        double z[16] = {0.0};
        const double expected[16] = {
            2.0, 0.0, 5.0, 0.0, 0.0, 2.0, 0.0, 5.0, -1.0, -3.0, -6.0, -8.0, -2.0, -4.0, -7.0, -9.0,
        };

        dlakf2_(&m, &n, a, &lda, b, d, e, z, &ldz);

        for (int col = 0; col < 4; col++) {
            for (int row = 0; row < 4; row++) {
                ASSERT_EQ_DBL(z[row + col * ldz], expected[row + col * 4], 0.0, "dlakf2 m1n2 entry");
            }
        }
    }

    TEST_CASE("m=2 n=1 copies A and D blocks and scales identity by B and E");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int ldz = 4;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double b[2] = {9.0, 0.0};
        double d[4] = {5.0, 6.0, 7.0, 8.0};
        double e[2] = {10.0, 0.0};
        double z[16] = {0.0};
        const double expected[16] = {
            1.0, 2.0, 5.0, 6.0, 3.0, 4.0, 7.0, 8.0, -9.0, 0.0, -10.0, 0.0, 0.0, -9.0, 0.0, -10.0,
        };

        dlakf2_(&m, &n, a, &lda, b, d, e, z, &ldz);

        for (int col = 0; col < 4; col++) {
            for (int row = 0; row < 4; row++) {
                ASSERT_EQ_DBL(z[row + col * ldz], expected[row + col * 4], 0.0, "dlakf2 m2n1 entry");
            }
        }
    }
}

int main(void) {
    srand(42);
    test_dlakf2_basic();
    print_test_summary("dlakf2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
