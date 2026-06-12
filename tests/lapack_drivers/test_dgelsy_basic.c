#include "../test_common.h"
#include <blas_reference.h>

#define GELSY_LABEL "dgelsy"
#define GELSY_TYPE double
#define GELSY_REAL_TYPE double
#define GELSY_CALL dgelsy_
#define GELSY_VALUE(real_part, imag_part) ((double)(real_part))
#define GELSY_QUERY_VALUE(buffer) ((buffer)[0])
#define GELSY_ASSERT_VALUE_EQ(actual, expected, tolerance)                                                             \
    ASSERT_EQ_DBL((actual), (expected), (tolerance), GELSY_LABEL " value mismatch")

#include "gelsy_real_test_template.h"

int main(void) {
    GELSY_RUN_REAL_TESTS();
    print_test_summary("dgelsy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
