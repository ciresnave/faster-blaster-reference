#include "../test_common.h"

extern void pzgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab,
                     int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);

#define PGBTRS_LABEL "pzgbtrs"
#define PGBTRS_SCALAR_TYPE double _Complex
#define PGBTRS_CALL pzgbtrs_
#define PGBTRS_TWO (2.0 + (0.0 * _Complex_I))
#define PGBTRS_FOUR (4.0 + (0.0 * _Complex_I))
#define PGBTRS_EIGHT (8.0 + (0.0 * _Complex_I))
#define PGBTRS_SENTINEL (99.0 + (0.0 * _Complex_I))
#define PGBTRS_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "pgbtrs_complex_test_template.h"

int main(void) {
    PGBTRS_RUN_COMPLEX_TESTS();
    print_test_summary("pzgbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}