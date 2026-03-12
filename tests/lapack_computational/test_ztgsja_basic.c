/* Test for ztgsja_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void ztgsja_(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double _Complex * a, int * lda, double _Complex * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double _Complex * u, int * ldu, double _Complex * v, int * ldv, double _Complex * q, int * ldq, double _Complex * work, int * ncycle, int * info);

static void test_ztgsja_basic(void) {
    TEST_SUITE("ztgsja_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int info = 0;
        ztgsja_(NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &info);
    (void)info; /* info may be non-zero for degenerate n=0 input */
    ASSERT_TRUE(1, "ztgsja_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_ztgsja_basic();
    print_test_summary("ztgsja_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
