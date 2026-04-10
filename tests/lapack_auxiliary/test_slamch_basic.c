/* Tests for slamch_ */
#include "../test_common.h"
#include <float.h>

extern float slamch_(const char *cmach);

static void test_slamch_core_constants(void) {
    TEST_SUITE("slamch_ core constants");
    TEST_CASE("Returns expected single-precision machine constants");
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
        float expected_eps = (FLT_ROUNDS == 1) ? (FLT_EPSILON * 0.5F) : FLT_EPSILON;

        ASSERT_EQ_FLT(slamch_(&e), expected_eps, 1.0e-7F, "E returns unit roundoff");
        ASSERT_EQ_FLT(slamch_(&p), expected_eps * (float)FLT_RADIX, 1.0e-7F, "P returns eps * radix");
        ASSERT_EQ_FLT(slamch_(&s), FLT_MIN, 0.0F, "S returns safe minimum");
        ASSERT_EQ_FLT(slamch_(&u), FLT_MIN, 0.0F, "U returns underflow threshold");
        ASSERT_EQ_FLT(slamch_(&b), (float)FLT_RADIX, 0.0F, "B returns radix");
        ASSERT_EQ_FLT(slamch_(&n), (float)FLT_MANT_DIG, 0.0F, "N returns mantissa digits");
        ASSERT_EQ_FLT(slamch_(&r), (FLT_ROUNDS == 1) ? 1.0F : 0.0F, 0.0F, "R returns rounding flag");
        ASSERT_EQ_FLT(slamch_(&m), (float)FLT_MIN_EXP, 0.0F, "M returns minimum exponent");
        ASSERT_EQ_FLT(slamch_(&l), (float)FLT_MAX_EXP, 0.0F, "L returns maximum exponent");
        ASSERT_EQ_FLT(slamch_(&o), FLT_MAX, 0.0F, "O returns overflow threshold");
    }
}

static void test_slamch_lowercase_and_invalid(void) {
    TEST_SUITE("slamch_ lowercase and invalid");
    TEST_CASE("Handles lowercase codes and returns zero for unsupported code");
    {
        char e = 'e';
        char p = 'p';
        char invalid = 'X';
        float expected_eps = (FLT_ROUNDS == 1) ? (FLT_EPSILON * 0.5F) : FLT_EPSILON;

        ASSERT_EQ_FLT(slamch_(&e), expected_eps, 1.0e-7F, "lowercase e works");
        ASSERT_EQ_FLT(slamch_(&p), expected_eps * (float)FLT_RADIX, 1.0e-7F, "lowercase p works");
        ASSERT_EQ_FLT(slamch_(&invalid), 0.0F, 0.0F, "invalid code returns zero");
    }
}

static void test_slamch_named_queries(void) {
    TEST_SUITE("slamch_ named selectors");
    TEST_CASE("Uses the Netlib one-character selector semantics for descriptive names");
    {
        char eps[] = "Epsilon";
        char safe[] = "Safe minimum";
        char prec[] = "Precision";
        char under[] = "Underflow threshold";
        float expected_eps = (FLT_ROUNDS == 1) ? (FLT_EPSILON * 0.5F) : FLT_EPSILON;

        ASSERT_EQ_FLT(slamch_(eps), expected_eps, 1.0e-7F, "named epsilon works");
        ASSERT_EQ_FLT(slamch_(safe), FLT_MIN, 0.0F, "named safe minimum works");
        ASSERT_EQ_FLT(slamch_(prec), expected_eps * (float)FLT_RADIX, 1.0e-7F, "named precision works");
        ASSERT_EQ_FLT(slamch_(under), FLT_MIN, 0.0F, "named underflow works");
    }
}

int main(void) {
    srand(42);
    test_slamch_core_constants();
    test_slamch_lowercase_and_invalid();
    test_slamch_named_queries();
    print_test_summary("slamch_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
