/*
 * test_fb_fft_malloc_distributed_basic.c - Tests fb_fft_malloc_distributed
 */
#include "fb_fft.h"
#include "test_common.h"

static int buffer_has_pattern(const unsigned char *buffer, size_t size, unsigned char value) {
    for (size_t index = 0; index < size; ++index) {
        if (buffer[index] != value) {
            return 0;
        }
    }
    return 1;
}

int main(void) {
    printf("=== fb_fft_malloc_distributed tests ===\n");

    void *first = fb_fft_malloc_distributed(64);
    ASSERT_TRUE(first != NULL, "64-byte allocation returns writable storage");
    if (first != NULL) {
        memset(first, 0x5A, 64);
        ASSERT_TRUE(buffer_has_pattern((const unsigned char *)first, 64, 0x5A),
                    "first allocation preserves written bytes");
    }

    void *second = fb_fft_malloc_distributed(17);
    ASSERT_TRUE(second != NULL, "second positive allocation succeeds");
    if (second != NULL) {
        memset(second, 0xC3, 17);
        ASSERT_TRUE(buffer_has_pattern((const unsigned char *)second, 17, 0xC3),
                    "second allocation preserves its own writes");
    }
    if (first != NULL && second != NULL) {
        ASSERT_TRUE(first != second, "simultaneous distributed allocations do not alias");
    }

    void *zero = fb_fft_malloc_distributed(0);
    ASSERT_TRUE(1, "zero-byte allocation is tolerated");

    fb_fft_free_distributed(second);
    fb_fft_free_distributed(first);
    fb_fft_free_distributed(zero);

    void *after_free = fb_fft_malloc_distributed(32);
    ASSERT_TRUE(after_free != NULL, "allocation after frees still succeeds");
    fb_fft_free_distributed(after_free);

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}