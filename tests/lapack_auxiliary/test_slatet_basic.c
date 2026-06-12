/* Tests for slatet_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slatet_(char *uplo, int *n, float *a, int *lda);

static void test_slatet_basic(void) {
    TEST_SUITE("slatet_ basic");

    TEST_CASE("Zero-fills the active matrix entries");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        float a[9] = {
            1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F,
        };

        slatet_(&uplo, &n, a, &lda);

        for (int i = 0; i < 9; ++i) {
            ASSERT_EQ_FLT(a[i], 0.0F, 0.0F, "slatet zero-fills matrix");
        }
    }

    TEST_CASE("Leaves data unchanged when lda is too small");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 2;
        float a[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};

        slatet_(&uplo, &n, a, &lda);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slatet invalid lda keeps a0");
        ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "slatet invalid lda keeps a3");
        ASSERT_EQ_FLT(a[5], 6.0F, 0.0F, "slatet invalid lda keeps a5");
    }
}

int main(void) {
    srand(42);
    test_slatet_basic();
    print_test_summary("slatet_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
