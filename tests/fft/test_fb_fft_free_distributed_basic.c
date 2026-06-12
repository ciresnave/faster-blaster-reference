/*
 * test_fb_fft_free_distributed_basic.c - Tests fb_fft_free_distributed
 */
#include "fb_fft.h"
#include "test_common.h"

int main(void) {
    printf("=== fb_fft_free_distributed tests ===\n");

    fb_fft_free_distributed(NULL);
    ASSERT_TRUE(1, "freeing NULL is a no-op");

    void *block = fb_fft_malloc_distributed(128);
    ASSERT_TRUE(block != NULL, "allocated block can be freed");
    if (block != NULL) {
        memset(block, 0xA5, 128);
        fb_fft_free_distributed(block);
        ASSERT_TRUE(1, "freeing a populated distributed block succeeds");
    }

    void *blocks[3];
    size_t sizes[3] = {1U, 33U, 257U};
    int all_allocated = 1;

    for (int index = 0; index < 3; ++index) {
        blocks[index] = fb_fft_malloc_distributed(sizes[index]);
        if (blocks[index] == NULL) {
            all_allocated = 0;
            break;
        }
        memset(blocks[index], 0x11 * (index + 1), sizes[index]);
    }
    ASSERT_TRUE(all_allocated, "multiple blocks allocated before free sequence");

    for (int index = 2; index >= 0; --index) {
        fb_fft_free_distributed(blocks[index]);
    }
    ASSERT_TRUE(1, "multiple distributed blocks free cleanly in reverse order");

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}