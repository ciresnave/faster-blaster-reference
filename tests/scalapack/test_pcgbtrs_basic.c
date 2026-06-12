#include "../test_common.h"

extern void pcgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab,
                     int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);

#define PGBTRS_LABEL "pcgbtrs"
#define PGBTRS_SCALAR_TYPE float _Complex
#define PGBTRS_CALL pcgbtrs_
#define PGBTRS_TWO (2.0F + (0.0F * _Complex_I))
#define PGBTRS_FOUR (4.0F + (0.0F * _Complex_I))
#define PGBTRS_EIGHT (8.0F + (0.0F * _Complex_I))
#define PGBTRS_SENTINEL (99.0F + (0.0F * _Complex_I))
#define PGBTRS_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "pgbtrs_complex_test_template.h"

int main(void) {
    PGBTRS_RUN_COMPLEX_TESTS();
    print_test_summary("pcgbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
