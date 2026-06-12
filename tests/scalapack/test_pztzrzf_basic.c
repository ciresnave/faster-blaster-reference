#include "../../include/scalapack_reference.h"

#define SCALAPACK_TZRZF_LABEL "pztzrzf"
#define SCALAPACK_TZRZF_TYPE double _Complex
#define SCALAPACK_TZRZF_VALUE(real, imag) (__builtin_complex((double)(real), (double)(imag)))
#define SCALAPACK_TZRZF_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                            \
        char real_label[128];                                                                                       \
        char imag_label[128];                                                                                       \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                             \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                             \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, real_label);                                        \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, imag_label);                                        \
    } while (0)
#define SCALAPACK_TZRZF_CALL(...) pztzrzf_(__VA_ARGS__)

#include "scalapack_tzrzf_test_template.h"