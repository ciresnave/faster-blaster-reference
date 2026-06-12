#ifndef SCALAPACK_PLARTG_FN
#error SCALAPACK_PLARTG_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_ALIAS_FN
#error SCALAPACK_PLARTG_ALIAS_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_LABEL
#error SCALAPACK_PLARTG_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_REAL_TYPE
#error SCALAPACK_PLARTG_REAL_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PLARTG_ASSERT_EQ
#error SCALAPACK_PLARTG_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"

static void test_general_case_matches_alias_and_expected(void) {
    TEST_SUITE(SCALAPACK_PLARTG_LABEL " basic");
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": general rotation matches alias and expected values");

    SCALAPACK_PLARTG_REAL_TYPE direct_f = (SCALAPACK_PLARTG_REAL_TYPE)3.0;
    SCALAPACK_PLARTG_REAL_TYPE direct_g = (SCALAPACK_PLARTG_REAL_TYPE)4.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_f = direct_f;
    SCALAPACK_PLARTG_REAL_TYPE alias_g = direct_g;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE direct_sn = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE direct_r = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_cs = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_sn = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_r = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    int ictxt = 17;

    SCALAPACK_PLARTG_FN(&direct_f, &direct_g, &direct_cs, &direct_sn, &direct_r, &ictxt);
    SCALAPACK_PLARTG_ALIAS_FN(&alias_f, &alias_g, &alias_cs, &alias_sn, &alias_r, &ictxt);

    SCALAPACK_PLARTG_ASSERT_EQ(alias_cs, direct_cs, SCALAPACK_PLARTG_LABEL " alias cs");
    SCALAPACK_PLARTG_ASSERT_EQ(alias_sn, direct_sn, SCALAPACK_PLARTG_LABEL " alias sn");
    SCALAPACK_PLARTG_ASSERT_EQ(alias_r, direct_r, SCALAPACK_PLARTG_LABEL " alias r");
    SCALAPACK_PLARTG_ASSERT_EQ(direct_cs, (SCALAPACK_PLARTG_REAL_TYPE)0.6,
                               SCALAPACK_PLARTG_LABEL " expected cs");
    SCALAPACK_PLARTG_ASSERT_EQ(direct_sn, (SCALAPACK_PLARTG_REAL_TYPE)0.8,
                               SCALAPACK_PLARTG_LABEL " expected sn");
    SCALAPACK_PLARTG_ASSERT_EQ(direct_r, (SCALAPACK_PLARTG_REAL_TYPE)5.0,
                               SCALAPACK_PLARTG_LABEL " expected r");
}

static void test_zero_g_matches_alias_and_expected(void) {
    TEST_CASE(SCALAPACK_PLARTG_LABEL ": zero-g quick return matches alias and expected values");

    SCALAPACK_PLARTG_REAL_TYPE direct_f = (SCALAPACK_PLARTG_REAL_TYPE)5.0;
    SCALAPACK_PLARTG_REAL_TYPE direct_g = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_f = direct_f;
    SCALAPACK_PLARTG_REAL_TYPE alias_g = direct_g;
    SCALAPACK_PLARTG_REAL_TYPE direct_cs = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE direct_sn = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE direct_r = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_cs = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_sn = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    SCALAPACK_PLARTG_REAL_TYPE alias_r = (SCALAPACK_PLARTG_REAL_TYPE)0.0;
    int ictxt = 23;

    SCALAPACK_PLARTG_FN(&direct_f, &direct_g, &direct_cs, &direct_sn, &direct_r, &ictxt);
    SCALAPACK_PLARTG_ALIAS_FN(&alias_f, &alias_g, &alias_cs, &alias_sn, &alias_r, &ictxt);

    SCALAPACK_PLARTG_ASSERT_EQ(alias_cs, direct_cs, SCALAPACK_PLARTG_LABEL " zero-g alias cs");
    SCALAPACK_PLARTG_ASSERT_EQ(alias_sn, direct_sn, SCALAPACK_PLARTG_LABEL " zero-g alias sn");
    SCALAPACK_PLARTG_ASSERT_EQ(alias_r, direct_r, SCALAPACK_PLARTG_LABEL " zero-g alias r");
    SCALAPACK_PLARTG_ASSERT_EQ(direct_cs, (SCALAPACK_PLARTG_REAL_TYPE)1.0,
                               SCALAPACK_PLARTG_LABEL " zero-g expected cs");
    SCALAPACK_PLARTG_ASSERT_EQ(direct_sn, (SCALAPACK_PLARTG_REAL_TYPE)0.0,
                               SCALAPACK_PLARTG_LABEL " zero-g expected sn");
    SCALAPACK_PLARTG_ASSERT_EQ(direct_r, (SCALAPACK_PLARTG_REAL_TYPE)5.0,
                               SCALAPACK_PLARTG_LABEL " zero-g expected r");
}

int main(void) {
    test_general_case_matches_alias_and_expected();
    test_zero_g_matches_alias_and_expected();
    print_test_summary(SCALAPACK_PLARTG_LABEL);
    return global_stats.failed_tests > 0 ? 1 : 0;
}