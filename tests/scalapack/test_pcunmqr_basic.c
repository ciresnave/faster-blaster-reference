#include "../../include/scalapack_reference.h"
#include "../test_common.h"

static void assert_pcunmqr_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0E-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0E-6F, label);
}

static void assert_pcunmqr_query_work(float _Complex actual, const char *label) {
    ASSERT_TRUE(crealf(actual) >= 1.0F, label);
    ASSERT_EQ_FLT(cimagf(actual), 0.0F, 1.0E-6F, label);
}

#define SCALAPACK_MQR_LABEL "pcunmqr"
#define SCALAPACK_MQR_TYPE float _Complex
#define SCALAPACK_MQR_VALUE(real, imag) __builtin_complex((float)(real), (float)(imag))
#define SCALAPACK_MQR_ASSERT_EQ(actual, expected, label) assert_pcunmqr_eq((actual), (expected), (label))
#define SCALAPACK_MQR_ASSERT_QUERY_WORK(actual, label) assert_pcunmqr_query_work((actual), (label))
#define SCALAPACK_MQR_CALL(...) pcunmqr_(__VA_ARGS__)
#define SCALAPACK_MQR_TRANS_APPLY 'C'

#include "scalapack_mqr_test_template.h"
