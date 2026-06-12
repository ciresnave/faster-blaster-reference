#include "../../include/scalapack_reference.h"

#define SCALAPACK_PTTRF_LABEL "pzpttrf"
#define SCALAPACK_PTTRF_REAL_TYPE double
#define SCALAPACK_PTTRF_TYPE double _Complex
#define SCALAPACK_PTTRF_VALUE(real, imag) (__builtin_complex((double)(real), (double)(imag)))
#define SCALAPACK_PTTRF_REAL_VALUE(real) ((double)(real))
#define SCALAPACK_PTTRF_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                            \
        char real_label[128];                                                                                       \
        char imag_label[128];                                                                                       \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                             \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                             \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, real_label);                                        \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, imag_label);                                        \
    } while (0)
#define SCALAPACK_PTTRF_CALL(...) pzpttrf_(__VA_ARGS__)
#define SCALAPACK_PTTRF_FACT_INPUT_D SCALAPACK_PTTRF_REAL_VALUE(4.0), SCALAPACK_PTTRF_REAL_VALUE(5.0)
#define SCALAPACK_PTTRF_FACT_INPUT_E SCALAPACK_PTTRF_VALUE(1.0, 1.0)
#define SCALAPACK_PTTRF_FACT_EXPECTED_D SCALAPACK_PTTRF_REAL_VALUE(4.0), SCALAPACK_PTTRF_REAL_VALUE(4.5)
#define SCALAPACK_PTTRF_FACT_EXPECTED_E SCALAPACK_PTTRF_VALUE(0.25, 0.25)
#define SCALAPACK_PTTRF_FAIL_INPUT_D SCALAPACK_PTTRF_REAL_VALUE(1.0), SCALAPACK_PTTRF_REAL_VALUE(1.0)
#define SCALAPACK_PTTRF_FAIL_INPUT_E SCALAPACK_PTTRF_VALUE(2.0, 0.0)
#define SCALAPACK_PTTRF_FAIL_EXPECTED_D SCALAPACK_PTTRF_REAL_VALUE(1.0), SCALAPACK_PTTRF_REAL_VALUE(-3.0)
#define SCALAPACK_PTTRF_FAIL_EXPECTED_E SCALAPACK_PTTRF_VALUE(2.0, 0.0)

#include "scalapack_pttrf_test_template.h"
