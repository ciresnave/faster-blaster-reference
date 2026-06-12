#ifndef LPGEMM_TEST_HELPERS_H
#define LPGEMM_TEST_HELPERS_H

#include "complex_math_builtins.h"

#include <stdint.h>
#include <string.h>

static uint16_t lpgemm_test_f32_to_bf16(float value) {
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return (uint16_t)(bits >> 16);
}

static float lpgemm_test_bf16_to_f32(uint16_t value) {
    uint32_t bits = (uint32_t)value << 16;
    float result;
    memcpy(&result, &bits, sizeof(result));
    return result;
}

static float lpgemm_test_gelu(float value) {
    return 0.5f * value * (1.0f + erff(value * 0.70710678f));
}

static float lpgemm_test_sigmoid(float value) {
    return 1.0f / (1.0f + expf(-value));
}

static float lpgemm_test_silu(float value) {
    return value / (1.0f + expf(-value));
}

#endif