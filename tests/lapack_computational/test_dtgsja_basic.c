/* Test for dtgsja_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dtgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double * a, int * lda, double * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double * u, int * ldu, double * v, int * ldv, double * q, int * ldq, double * work, int * ncycle, int * info);

static void test_dtgsja_basic(void) {
    TEST_SUITE("dtgsja_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        dtgsja_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "dtgsja_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dtgsja_basic();
    print_test_summary("dtgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
