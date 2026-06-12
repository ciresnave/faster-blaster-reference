#include "../test_common.h"
#include <blas_reference.h>

#define GELSS_LABEL "dgelss"
#define GELSS_TYPE double
#define GELSS_REAL_TYPE double
#define GELSS_CALL dgelss_
#define GELSS_VALUE(real_part, imag_part) ((double)(real_part))
#define GELSS_QUERY_VALUE(buffer) ((buffer)[0])
#define GELSS_ASSERT_REAL_EQ(actual, expected, tolerance)                                                              \
    ASSERT_EQ_DBL((actual), (expected), (tolerance), GELSS_LABEL " real result mismatch")
#define GELSS_ASSERT_VALUE_EQ(actual, expected, tolerance)                                                             \
    ASSERT_EQ_DBL((actual), (expected), (tolerance), GELSS_LABEL " value mismatch")

#include "gelss_real_test_template.h"

int main(void) {
    GELSS_RUN_REAL_TESTS();
    print_test_summary("dgelss");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
