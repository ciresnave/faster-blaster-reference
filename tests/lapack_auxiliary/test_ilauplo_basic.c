/* Deterministic tests for ilauplo_. */
#include "../test_common.h"

extern int ilauplo_(const char *uplo);

static void test_ilauplo_basic(void) {
    TEST_SUITE("ilauplo_ basic");

    TEST_CASE("recognizes upper-triangular selectors");
    {
        ASSERT_EQ_INT(ilauplo_("U"), 121, "ilauplo_ uppercase U");
        ASSERT_EQ_INT(ilauplo_("u"), 121, "ilauplo_ lowercase u");
    }

    TEST_CASE("recognizes lower-triangular selectors");
    {
        ASSERT_EQ_INT(ilauplo_("L"), 122, "ilauplo_ uppercase L");
        ASSERT_EQ_INT(ilauplo_("l"), 122, "ilauplo_ lowercase l");
    }

    TEST_CASE("invalid selectors return minus one");
    {
        ASSERT_EQ_INT(ilauplo_("X"), -1, "ilauplo_ invalid code");
        ASSERT_EQ_INT(ilauplo_("0"), -1, "ilauplo_ numeric code");
    }
}

int main(void) {
    srand(42);
    test_ilauplo_basic();
    print_test_summary("ilauplo_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}