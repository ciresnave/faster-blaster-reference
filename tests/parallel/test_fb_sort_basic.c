/*
 * test_fb_sort_basic.c — sort, argsort, topk, unique
 */
#include "fb_parallel.h"
#include "test_common.h"


static int is_ascending_u32(int n, const uint32_t *a) {
    for (int i = 1; i < n; i++) {
        if (a[i] < a[i - 1])
            return 0;
    }
    return 1;
}

int main(void) {
    printf("=== fb_parallel sort tests ===\n");

    /* fb_sort_u32: reverse-sorted array should become ascending */
    uint32_t keys[6] = {6, 5, 3, 4, 1, 2};
    fb_status_t st = fb_sort_u32(6, keys);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sort_u32 status");
    ASSERT_EQ_INT(is_ascending_u32(6, keys), 1, "sort_u32 ascending");
    ASSERT_EQ_INT((int)keys[0], 1, "sort_u32[0]=1");
    ASSERT_EQ_INT((int)keys[5], 6, "sort_u32[5]=6");

    /* fb_argsort_s: indices should yield sorted order */
    float xf[5] = {3.0f, 1.0f, 4.0f, 1.0f, 5.0f};
    int idx[5] = {0};
    st = fb_argsort_s(5, xf, idx);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "argsort_s status");
    /* xf[idx[0]] <= xf[idx[1]] <= ... */
    int asc = 1;
    for (int i = 1; i < 5; i++) {
        if (xf[idx[i]] < xf[idx[i - 1]]) {
            asc = 0;
            break;
        }
    }
    ASSERT_EQ_INT(asc, 1, "argsort_s produces sorted order");

    /* fb_topk_s: top-2 of [3,1,4,1,5,9,2,6] should be 9 and 6 */
    float src[8] = {3.0f, 1.0f, 4.0f, 1.0f, 5.0f, 9.0f, 2.0f, 6.0f};
    float kvals[2] = {0};
    int kidx[2] = {0};
    st = fb_topk_s(8, 2, src, kvals, kidx);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "topk_s status");
    /* largest of the two top values must be 9 */
    float top_max = kvals[0] > kvals[1] ? kvals[0] : kvals[1];
    ASSERT_EQ_FLT(top_max, 9.0f, 1e-5f, "topk_s max=9");

    /* fb_unique_u32: [1,1,2,3,3,4] -> [1,2,3,4], count=4
       NOTE: unique requires sorted input */
    uint32_t ukeys[6] = {1, 1, 2, 3, 3, 4};
    uint32_t uout[6] = {0};
    int un = 0;
    st = fb_unique_u32(6, ukeys, uout, &un);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "unique_u32 status");
    ASSERT_EQ_INT(un, 4, "unique_u32 count=4");
    ASSERT_EQ_INT((int)uout[0], 1, "unique[0]=1");
    ASSERT_EQ_INT((int)uout[3], 4, "unique[3]=4");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
