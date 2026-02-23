/*
 * test_fb_scatter_basic.c — gather, scatter, compress, clamp, histogram
 */
#include "fb_parallel.h"
#include "test_common.h"


int main(void) {
    printf("=== fb_parallel scatter/gather tests ===\n");

    /* fb_gather_s: out[i] = src[idx[i]] */
    float src[5] = {10.0f, 20.0f, 30.0f, 40.0f, 50.0f};
    int gidx[3] = {4, 2, 0};
    float gout[3] = {0};
    fb_status_t st = fb_gather_s(3, src, gidx, gout);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "gather_s status");
    ASSERT_EQ_FLT(gout[0], 50.0f, 1e-5f, "gather[0]=50");
    ASSERT_EQ_FLT(gout[1], 30.0f, 1e-5f, "gather[1]=30");
    ASSERT_EQ_FLT(gout[2], 10.0f, 1e-5f, "gather[2]=10");

    /* fb_scatter_s: dst[idx[i]] = src[i] */
    float svals[3] = {100.0f, 200.0f, 300.0f};
    int sidx[3] = {1, 3, 0};
    float dst[5] = {0};
    st = fb_scatter_s(3, svals, sidx, dst, 5);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "scatter_s status");
    ASSERT_EQ_FLT(dst[0], 300.0f, 1e-5f, "scatter dst[0]=300");
    ASSERT_EQ_FLT(dst[1], 100.0f, 1e-5f, "scatter dst[1]=100");
    ASSERT_EQ_FLT(dst[3], 200.0f, 1e-5f, "scatter dst[3]=200");

    /* fb_compress_s: keep elements where mask[i]!=0 */
    float data[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    int mask[6] = {1, 0, 1, 0, 1, 1};
    float cout[6] = {0};
    int cn = 0;
    st = fb_compress_s(6, data, mask, cout, &cn);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "compress_s status");
    ASSERT_EQ_INT(cn, 4, "compress count=4");
    ASSERT_EQ_FLT(cout[0], 1.0f, 1e-5f, "compress[0]=1");
    ASSERT_EQ_FLT(cout[1], 3.0f, 1e-5f, "compress[1]=3");
    ASSERT_EQ_FLT(cout[2], 5.0f, 1e-5f, "compress[2]=5");
    ASSERT_EQ_FLT(cout[3], 6.0f, 1e-5f, "compress[3]=6");

    /* fb_clamp_s: values clamped to [2, 4] */
    float cx[5] = {0.0f, 1.0f, 3.0f, 5.0f, 7.0f};
    float cy[5] = {0};
    st = fb_clamp_s(5, cx, 2.0f, 4.0f, cy);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "clamp_s status");
    ASSERT_EQ_FLT(cy[0], 2.0f, 1e-5f, "clamp[0]=2");
    ASSERT_EQ_FLT(cy[1], 2.0f, 1e-5f, "clamp[1]=2");
    ASSERT_EQ_FLT(cy[2], 3.0f, 1e-5f, "clamp[2]=3");
    ASSERT_EQ_FLT(cy[3], 4.0f, 1e-5f, "clamp[3]=4");
    ASSERT_EQ_FLT(cy[4], 4.0f, 1e-5f, "clamp[4]=4");

    /* fb_histogram_u32: values 0,1,2,1,2,2 with 3 bins → [1, 2, 3] */
    uint32_t hvals[6] = {0, 1, 2, 1, 2, 2};
    uint64_t hbins[3] = {0};
    st = fb_histogram_u32(6, hvals, 3, hbins);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "histogram_u32 status");
    ASSERT_EQ_INT((int)hbins[0], 1, "histo bin[0]=1");
    ASSERT_EQ_INT((int)hbins[1], 2, "histo bin[1]=2");
    ASSERT_EQ_INT((int)hbins[2], 3, "histo bin[2]=3");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
