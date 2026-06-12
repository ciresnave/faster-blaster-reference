/* Deterministic tests for ilaenv_. */
#include "../test_common.h"

extern int ilaenv_(const int *ispec, const char *name, const char *opts, const int *n1, const int *n2, const int *n3,
                   const int *n4);

static void test_ilaenv_basic(void) {
    TEST_SUITE("ilaenv_ basic");

    TEST_CASE("Returns a small block size for small problems");
    {
        int ispec = 1;
        int n1 = 32;
        int n2 = 0;
        int n3 = 0;
        int n4 = 0;
        ASSERT_EQ_INT(16, ilaenv_(&ispec, "SGEQRF", " ", &n1, &n2, &n3, &n4), "ilaenv_ picks the small block size");
    }

    TEST_CASE("Returns a medium block size for medium problems");
    {
        int ispec = 1;
        int n1 = 128;
        int n2 = 0;
        int n3 = 0;
        int n4 = 0;
        ASSERT_EQ_INT(32, ilaenv_(&ispec, "DGEQRF", " ", &n1, &n2, &n3, &n4), "ilaenv_ picks the medium block size");
    }

    TEST_CASE("Returns the single-processor fallback");
    {
        int ispec = 7;
        int n1 = 0;
        int n2 = 0;
        int n3 = 0;
        int n4 = 0;
        ASSERT_EQ_INT(1, ilaenv_(&ispec, "SORMQR", "LT", &n1, &n2, &n3, &n4), "ilaenv_ reports one processor");
    }

    TEST_CASE("Returns fallback for an unknown specification");
    {
        int ispec = 99;
        int n1 = 0;
        int n2 = 0;
        int n3 = 0;
        int n4 = 0;
        ASSERT_EQ_INT(1, ilaenv_(&ispec, "SGEBRD", " ", &n1, &n2, &n3, &n4), "ilaenv_ falls back to 1");
    }
}

int main(void) {
    srand(42);
    test_ilaenv_basic();
    print_test_summary("ilaenv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
