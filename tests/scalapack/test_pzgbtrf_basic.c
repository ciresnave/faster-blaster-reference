#include "../test_common.h"

extern void pzgbtrf_(int *n, int *kl, int *ku, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv,
                     int *info);

#define PGBTRF_LABEL "pzgbtrf"
#define PGBTRF_SCALAR_TYPE double _Complex
#define PGBTRF_CALL pzgbtrf_
#define PGBTRF_FOUR (4.0 + (0.0 * _Complex_I))
#define PGBTRF_SENTINEL (99.0 + (0.0 * _Complex_I))
#define PGBTRF_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "pgbtrf_complex_test_template.h"

int main(void) {
    PGBTRF_RUN_COMPLEX_TESTS();
    print_test_summary("pzgbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
