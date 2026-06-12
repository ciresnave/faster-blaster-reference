#include "../../include/scalapack_reference.h"
#include "../test_common.h"

static void assert_pzunmqr_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0E-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0E-12, label);
}

static void assert_pzunmqr_query_work(double _Complex actual, const char *label) {
    ASSERT_TRUE(creal(actual) >= 1.0, label);
    ASSERT_EQ_DBL(cimag(actual), 0.0, 1.0E-12, label);
}

#define SCALAPACK_MQR_LABEL "pzunmqr"
#define SCALAPACK_MQR_TYPE double _Complex
#define SCALAPACK_MQR_VALUE(real, imag) __builtin_complex((double)(real), (double)(imag))
#define SCALAPACK_MQR_ASSERT_EQ(actual, expected, label) assert_pzunmqr_eq((actual), (expected), (label))
#define SCALAPACK_MQR_ASSERT_QUERY_WORK(actual, label) assert_pzunmqr_query_work((actual), (label))
#define SCALAPACK_MQR_CALL(...) pzunmqr_(__VA_ARGS__)
#define SCALAPACK_MQR_TRANS_APPLY 'C'

#include "scalapack_mqr_test_template.h"
