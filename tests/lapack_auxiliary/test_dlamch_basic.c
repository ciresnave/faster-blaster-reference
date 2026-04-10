/* Tests for dlamch_ */
#include "../test_common.h"
#include <float.h>

extern double dlamch_(const char *cmach);

static void test_dlamch_core_constants(void) {
    TEST_SUITE("dlamch_ core constants");
    TEST_CASE("Returns expected double-precision machine constants");
    {
        char e = 'E';
        char p = 'P';
        char s = 'S';
        char u = 'U';
        char b = 'B';
        char n = 'N';
        char r = 'R';
        char m = 'M';
        char l = 'L';
        char o = 'O';
        double expected_eps = (FLT_ROUNDS == 1) ? (DBL_EPSILON * 0.5) : DBL_EPSILON;

        ASSERT_EQ_DBL(dlamch_(&e), expected_eps, 1.0e-15, "E returns unit roundoff");
        ASSERT_EQ_DBL(dlamch_(&p), expected_eps * (double)FLT_RADIX, 1.0e-15, "P returns eps * radix");
        ASSERT_EQ_DBL(dlamch_(&s), DBL_MIN, 0.0, "S returns safe minimum");
        ASSERT_EQ_DBL(dlamch_(&u), DBL_MIN, 0.0, "U returns underflow threshold");
        ASSERT_EQ_DBL(dlamch_(&b), (double)FLT_RADIX, 0.0, "B returns radix");
        ASSERT_EQ_DBL(dlamch_(&n), (double)DBL_MANT_DIG, 0.0, "N returns mantissa digits");
        ASSERT_EQ_DBL(dlamch_(&r), (FLT_ROUNDS == 1) ? 1.0 : 0.0, 0.0, "R returns rounding flag");
        ASSERT_EQ_DBL(dlamch_(&m), (double)DBL_MIN_EXP, 0.0, "M returns minimum exponent");
        ASSERT_EQ_DBL(dlamch_(&l), (double)DBL_MAX_EXP, 0.0, "L returns maximum exponent");
        ASSERT_EQ_DBL(dlamch_(&o), DBL_MAX, 0.0, "O returns overflow threshold");
    }
}

static void test_dlamch_lowercase_and_invalid(void) {
    TEST_SUITE("dlamch_ lowercase and invalid");
    TEST_CASE("Handles lowercase codes and returns zero for unsupported code");
    {
        char e = 'e';
        char p = 'p';
        char invalid = 'X';
        double expected_eps = (FLT_ROUNDS == 1) ? (DBL_EPSILON * 0.5) : DBL_EPSILON;

        ASSERT_EQ_DBL(dlamch_(&e), expected_eps, 1.0e-15, "lowercase e works");
        ASSERT_EQ_DBL(dlamch_(&p), expected_eps * (double)FLT_RADIX, 1.0e-15, "lowercase p works");
        ASSERT_EQ_DBL(dlamch_(&invalid), 0.0, 0.0, "invalid code returns zero");
    }
}

static void test_dlamch_named_queries(void) {
    TEST_SUITE("dlamch_ named selectors");
    TEST_CASE("Uses the Netlib one-character selector semantics for descriptive names");
    {
        char eps[] = "Epsilon";
        char safe[] = "Safe minimum";
        char prec[] = "Precision";
        char under[] = "Underflow threshold";
        double expected_eps = (FLT_ROUNDS == 1) ? (DBL_EPSILON * 0.5) : DBL_EPSILON;

        ASSERT_EQ_DBL(dlamch_(eps), expected_eps, 1.0e-15, "named epsilon works");
        ASSERT_EQ_DBL(dlamch_(safe), DBL_MIN, 0.0, "named safe minimum works");
        ASSERT_EQ_DBL(dlamch_(prec), expected_eps * (double)FLT_RADIX, 1.0e-15, "named precision works");
        ASSERT_EQ_DBL(dlamch_(under), DBL_MIN, 0.0, "named underflow works");
    }
}

int main(void) {
    srand(42);
    test_dlamch_core_constants();
    test_dlamch_lowercase_and_invalid();
    test_dlamch_named_queries();
    print_test_summary("dlamch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
