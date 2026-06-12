#include "../test_common.h"

extern void pcgbtrf_(int *n, int *kl, int *ku, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv,
                     int *info);

#define PGBTRF_LABEL "pcgbtrf"
#define PGBTRF_SCALAR_TYPE float _Complex
#define PGBTRF_CALL pcgbtrf_
#define PGBTRF_FOUR (4.0F + (0.0F * _Complex_I))
#define PGBTRF_SENTINEL (99.0F + (0.0F * _Complex_I))
#define PGBTRF_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "pgbtrf_complex_test_template.h"

int main(void) {
    PGBTRF_RUN_COMPLEX_TESTS();
    print_test_summary("pcgbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
