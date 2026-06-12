/* Deterministic tests for iladiag_. */
#include "../test_common.h"

extern int iladiag_(const char *diag);

static void test_iladiag_basic(void) {
    TEST_SUITE("iladiag_ basic");

    TEST_CASE("recognizes non-unit diagonal selectors");
    {
        ASSERT_EQ_INT(iladiag_("N"), 131, "iladiag_ uppercase N");
        ASSERT_EQ_INT(iladiag_("n"), 131, "iladiag_ lowercase n");
    }

    TEST_CASE("recognizes unit diagonal selectors");
    {
        ASSERT_EQ_INT(iladiag_("U"), 132, "iladiag_ uppercase U");
        ASSERT_EQ_INT(iladiag_("u"), 132, "iladiag_ lowercase u");
    }

    TEST_CASE("invalid selectors return minus one");
    {
        ASSERT_EQ_INT(iladiag_("X"), -1, "iladiag_ invalid code");
        ASSERT_EQ_INT(iladiag_("0"), -1, "iladiag_ numeric code");
    }
}

int main(void) {
    srand(42);
    test_iladiag_basic();
    print_test_summary("iladiag_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}