/* tests/blas_l3/test_mixed_precision_gemm_basic.c
 * Basic correctness tests for mixed-precision GEMM extensions:
 *   cblas_gemm_bf16bf16f32, cblas_gemm_f16f16f32,
 *   cblas_gemm_s8s8s32, cblas_gemm_s8u8s32,
 *   cblas_gemm_e4m3e4m3f32, cblas_gemm_e5m2e5m2f32
 */

#include <stdint.h>
#include <string.h>
#include "complex_math_builtins.h"
#include "../test_common.h"

/* Bring in declarations */
#include <blas_reference.h>

/* ------------------------------------------------------------------ */
/* Encoding helpers for test inputs                                    */
/* ------------------------------------------------------------------ */

/* float32 → BF16 (truncate low 16 bits) */
static uint16_t f32_to_bf16(float f) {
    uint32_t u;
    memcpy(&u, &f, sizeof u);
    return (uint16_t)(u >> 16);
}

/* float32 → FP16 (IEEE 754 half precision) */
static uint16_t f32_to_f16(float f) {
    uint32_t u;
    memcpy(&u, &f, sizeof u);
    uint32_t sign = (u >> 31) & 0x1u;
    int32_t  exp  = (int32_t)((u >> 23) & 0xFFu) - 127 + 15;
    uint32_t mant = (u >> 13) & 0x3FFu;
    if (exp <= 0)  { return (uint16_t)(sign << 15); }           /* underflow → ±0 */
    if (exp >= 31) { return (uint16_t)((sign << 15) | 0x7C00);} /* overflow → ±Inf */
    return (uint16_t)((sign << 15) | ((uint32_t)exp << 10) | mant);
}

/* float32 → FP8 E4M3 (exponent bias=7, no Inf, NaN=all-ones) */
static uint8_t f32_to_fp8_e4m3(float f) {
    if (f == 0.0f) return 0;
    uint32_t u;
    memcpy(&u, &f, sizeof u);
    uint8_t sign = (u >> 31) & 1u;
    int32_t exp  = (int32_t)((u >> 23) & 0xFFu) - 127 + 7;
    uint8_t mant = (uint8_t)((u >> 20) & 0x7u);
    if (exp <= 0)  { return (uint8_t)(sign << 7); }
    if (exp >= 15) { return (uint8_t)((sign << 7) | 0x7E); } /* clamp to max normal */
    return (uint8_t)((sign << 7) | ((uint8_t)exp << 3) | mant);
}

/* float32 → FP8 E5M2 (exponent bias=15) */
static uint8_t f32_to_fp8_e5m2(float f) {
    if (f == 0.0f) return 0;
    uint32_t u;
    memcpy(&u, &f, sizeof u);
    uint8_t sign = (u >> 31) & 1u;
    int32_t exp  = (int32_t)((u >> 23) & 0xFFu) - 127 + 15;
    uint8_t mant = (uint8_t)((u >> 21) & 0x3u);
    if (exp <= 0)  { return (uint8_t)(sign << 7); }
    if (exp >= 31) { return (uint8_t)((sign << 7) | 0x7C); } /* clamp */
    return (uint8_t)((sign << 7) | ((uint8_t)exp << 2) | mant);
}

/* CblasRowMajor=101, CblasNoTrans=111 (OpenBLAS/CBLAS constants) */
#define ROW_MAJOR 101
#define NO_TRANS  111

/* ------------------------------------------------------------------ */
/* Test: BF16×BF16→F32                                                 */
/* ------------------------------------------------------------------ */
static void test_bf16_gemm(void) {
    TEST_SUITE("Mixed-Precision GEMM");
    TEST_CASE("BF16xBF16->F32: 2x2 identity multiply");
    {
        /* A = I, B = [[1,2],[3,4]], expected C = B */
        uint16_t A[4] = {
            f32_to_bf16(1.0f), f32_to_bf16(0.0f),
            f32_to_bf16(0.0f), f32_to_bf16(1.0f)
        };
        uint16_t B[4] = {
            f32_to_bf16(1.0f), f32_to_bf16(2.0f),
            f32_to_bf16(3.0f), f32_to_bf16(4.0f)
        };
        float C[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        cblas_gemm_bf16bf16f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                               2, 2, 2, 1.0f,
                               A, 2, B, 2,
                               0.0f, C, 2);
        ASSERT_EQ_FLT(C[0], 1.0f, 0.01f, "C[0] should be 1");
        ASSERT_EQ_FLT(C[1], 2.0f, 0.01f, "C[1] should be 2");
        ASSERT_EQ_FLT(C[2], 3.0f, 0.01f, "C[2] should be 3");
        ASSERT_EQ_FLT(C[3], 4.0f, 0.01f, "C[3] should be 4");
    }
    TEST_CASE("BF16xBF16->F32: scalar alpha/beta");
    {
        /* A = [[2]], B = [[3]], C_in = [[10]] → C = 2*6 + 0.5*10 = 17 */
        uint16_t A[1] = { f32_to_bf16(2.0f) };
        uint16_t B[1] = { f32_to_bf16(3.0f) };
        float C[1] = { 10.0f };
        cblas_gemm_bf16bf16f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                               1, 1, 1, 2.0f, A, 1, B, 1, 0.5f, C, 1);
        ASSERT_EQ_FLT(C[0], 17.0f, 0.1f, "C[0] should be 17 (2*2*3 + 0.5*10)");
    }
}

/* ------------------------------------------------------------------ */
/* Test: FP16×FP16→F32                                                 */
/* ------------------------------------------------------------------ */
static void test_f16_gemm(void) {
    TEST_CASE("F16xF16->F32: 2x2 identity multiply");
    {
        uint16_t A[4] = {
            f32_to_f16(1.0f), f32_to_f16(0.0f),
            f32_to_f16(0.0f), f32_to_f16(1.0f)
        };
        uint16_t B[4] = {
            f32_to_f16(2.0f), f32_to_f16(3.0f),
            f32_to_f16(5.0f), f32_to_f16(7.0f)
        };
        float C[4] = {0};
        cblas_gemm_f16f16f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                             2, 2, 2, 1.0f, A, 2, B, 2, 0.0f, C, 2);
        ASSERT_EQ_FLT(C[0], 2.0f, 0.02f, "C[0] should be 2");
        ASSERT_EQ_FLT(C[1], 3.0f, 0.02f, "C[1] should be 3");
        ASSERT_EQ_FLT(C[2], 5.0f, 0.02f, "C[2] should be 5");
        ASSERT_EQ_FLT(C[3], 7.0f, 0.02f, "C[3] should be 7");
    }
    TEST_CASE("F16xF16->F32: scalar alpha");
    {
        uint16_t A[1] = { f32_to_f16(4.0f) };
        uint16_t B[1] = { f32_to_f16(3.0f) };
        float C[1] = { 0.0f };
        cblas_gemm_f16f16f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                             1, 1, 1, 2.0f, A, 1, B, 1, 0.0f, C, 1);
        ASSERT_EQ_FLT(C[0], 24.0f, 0.1f, "C[0] should be 24 (2*4*3)");
    }
}

/* ------------------------------------------------------------------ */
/* Test: S8×S8→S32                                                     */
/* ------------------------------------------------------------------ */
static void test_s8s8s32_gemm(void) {
    TEST_CASE("S8xS8->S32: 2x2 multiply");
    {
        /* A = [[1,2],[3,4]], B = [[1,0],[0,1]], C = A */
        int8_t A[4] = {1, 2, 3, 4};
        int8_t B[4] = {1, 0, 0, 1};
        int32_t C[4] = {0, 0, 0, 0};
        cblas_gemm_s8s8s32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                           2, 2, 2, 1.0f, A, 2, B, 2, 0.0f, C, 2);
        ASSERT_TRUE(C[0] == 1, "C[0] should be 1");
        ASSERT_TRUE(C[1] == 2, "C[1] should be 2");
        ASSERT_TRUE(C[2] == 3, "C[2] should be 3");
        ASSERT_TRUE(C[3] == 4, "C[3] should be 4");
    }
    TEST_CASE("S8xS8->S32: negative values");
    {
        int8_t A[1] = {-5};
        int8_t B[1] = {3};
        int32_t C[1] = {0};
        cblas_gemm_s8s8s32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                           1, 1, 1, 1.0f, A, 1, B, 1, 0.0f, C, 1);
        ASSERT_TRUE(C[0] == -15, "C[0] should be -15");
    }
    TEST_CASE("S8xS8->S32: alpha/beta scaling");
    {
        /* 1x1: 2 * (3*7) + 3 * 10 = 42 + 30 = 72 */
        int8_t A[1] = {3};
        int8_t B[1] = {7};
        int32_t C[1] = {10};
        cblas_gemm_s8s8s32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                           1, 1, 1, 2.0f, A, 1, B, 1, 3.0f, C, 1);
        ASSERT_TRUE(C[0] == 72, "C[0] should be 72 (2*3*7 + 3*10)");
    }
}

/* ------------------------------------------------------------------ */
/* Test: S8×U8→S32                                                     */
/* ------------------------------------------------------------------ */
static void test_s8u8s32_gemm(void) {
    TEST_CASE("S8xU8->S32: basic multiply");
    {
        int8_t  A[4] = {1, 2, 3, 4};
        uint8_t B[4] = {1, 0, 0, 1};
        int32_t C[4] = {0, 0, 0, 0};
        cblas_gemm_s8u8s32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                           2, 2, 2, 1.0f, A, 2, B, 2, 0.0f, C, 2);
        ASSERT_TRUE(C[0] == 1, "C[0]=1");
        ASSERT_TRUE(C[1] == 2, "C[1]=2");
        ASSERT_TRUE(C[2] == 3, "C[2]=3");
        ASSERT_TRUE(C[3] == 4, "C[3]=4");
    }
    TEST_CASE("S8xU8->S32: negative A times unsigned B");
    {
        int8_t  A[1] = {-4};
        uint8_t B[1] = {5};
        int32_t C[1] = {0};
        cblas_gemm_s8u8s32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                           1, 1, 1, 1.0f, A, 1, B, 1, 0.0f, C, 1);
        ASSERT_TRUE(C[0] == -20, "C[0] should be -20");
    }
}

/* ------------------------------------------------------------------ */
/* Test: E4M3×E4M3→F32                                                 */
/* ------------------------------------------------------------------ */
static void test_e4m3_gemm(void) {
    TEST_CASE("FP8-E4M3 x FP8-E4M3 -> F32: identity multiply");
    {
        uint8_t A[4] = {
            f32_to_fp8_e4m3(1.0f), f32_to_fp8_e4m3(0.0f),
            f32_to_fp8_e4m3(0.0f), f32_to_fp8_e4m3(1.0f)
        };
        uint8_t B[4] = {
            f32_to_fp8_e4m3(2.0f), f32_to_fp8_e4m3(3.0f),
            f32_to_fp8_e4m3(4.0f), f32_to_fp8_e4m3(5.0f)
        };
        float C[4] = {0};
        cblas_gemm_e4m3e4m3f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                               2, 2, 2, 1.0f, A, 2, B, 2, 0.0f, C, 2);
        ASSERT_EQ_FLT(C[0], 2.0f, 0.1f, "C[0] should be ~2");
        ASSERT_EQ_FLT(C[1], 3.0f, 0.1f, "C[1] should be ~3");
        ASSERT_EQ_FLT(C[2], 4.0f, 0.1f, "C[2] should be ~4");
        ASSERT_EQ_FLT(C[3], 5.0f, 0.1f, "C[3] should be ~5");
    }
    TEST_CASE("FP8-E4M3 x FP8-E4M3 -> F32: 1x1 multiply");
    {
        uint8_t A[1] = { f32_to_fp8_e4m3(2.0f) };
        uint8_t B[1] = { f32_to_fp8_e4m3(3.0f) };
        float C[1] = {0.0f};
        cblas_gemm_e4m3e4m3f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                               1, 1, 1, 1.0f, A, 1, B, 1, 0.0f, C, 1);
        ASSERT_EQ_FLT(C[0], 6.0f, 0.2f, "C[0] should be ~6");
    }
}

/* ------------------------------------------------------------------ */
/* Test: E5M2×E5M2→F32                                                 */
/* ------------------------------------------------------------------ */
static void test_e5m2_gemm(void) {
    TEST_CASE("FP8-E5M2 x FP8-E5M2 -> F32: identity multiply");
    {
        uint8_t A[4] = {
            f32_to_fp8_e5m2(1.0f), f32_to_fp8_e5m2(0.0f),
            f32_to_fp8_e5m2(0.0f), f32_to_fp8_e5m2(1.0f)
        };
        uint8_t B[4] = {
            f32_to_fp8_e5m2(3.0f), f32_to_fp8_e5m2(4.0f),
            f32_to_fp8_e5m2(5.0f), f32_to_fp8_e5m2(6.0f)
        };
        float C[4] = {0};
        cblas_gemm_e5m2e5m2f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                               2, 2, 2, 1.0f, A, 2, B, 2, 0.0f, C, 2);
        ASSERT_EQ_FLT(C[0], 3.0f, 0.1f, "C[0] should be ~3");
        ASSERT_EQ_FLT(C[1], 4.0f, 0.1f, "C[1] should be ~4");
        ASSERT_EQ_FLT(C[2], 5.0f, 0.1f, "C[2] should be ~5");
        ASSERT_EQ_FLT(C[3], 6.0f, 0.1f, "C[3] should be ~6");
    }
    TEST_CASE("FP8-E5M2 x FP8-E5M2 -> F32: 1x1 multiply");
    {
        uint8_t A[1] = { f32_to_fp8_e5m2(4.0f) };
        uint8_t B[1] = { f32_to_fp8_e5m2(4.0f) };
        float C[1] = {0.0f};
        cblas_gemm_e5m2e5m2f32(ROW_MAJOR, NO_TRANS, NO_TRANS,
                               1, 1, 1, 1.0f, A, 1, B, 1, 0.0f, C, 1);
        ASSERT_EQ_FLT(C[0], 16.0f, 0.5f, "C[0] should be ~16");
    }
}

/* ------------------------------------------------------------------ */
int main(void) {
    test_bf16_gemm();
    test_f16_gemm();
    test_s8s8s32_gemm();
    test_s8u8s32_gemm();
    test_e4m3_gemm();
    test_e5m2_gemm();
    print_test_summary("Mixed-Precision GEMM");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
