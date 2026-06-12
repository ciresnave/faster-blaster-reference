#ifndef SORT_TEST_HELPERS_H
#define SORT_TEST_HELPERS_H

#include "fb_parallel.h"
#include "test_common.h"

#include <stdint.h>

static inline void fail_message(const char *message) {
    fprintf(stderr, "  FAIL: %s\n", message);
    global_stats.failed_tests++;
    global_stats.total_tests++;
}

static inline int is_ascending_u32(int n, const uint32_t *values) {
    for (int index = 1; index < n; index++) {
        if (values[index] < values[index - 1]) {
            return 0;
        }
    }
    return 1;
}

static inline int is_ascending_u64(int n, const uint64_t *values) {
    for (int index = 1; index < n; index++) {
        if (values[index] < values[index - 1]) {
            return 0;
        }
    }
    return 1;
}

static inline int is_ascending_i32(int n, const int32_t *values) {
    for (int index = 1; index < n; index++) {
        if (values[index] < values[index - 1]) {
            return 0;
        }
    }
    return 1;
}

static inline int is_ascending_float(int n, const float *values) {
    for (int index = 1; index < n; index++) {
        if (values[index] < values[index - 1]) {
            return 0;
        }
    }
    return 1;
}

static inline int is_ascending_double(int n, const double *values) {
    for (int index = 1; index < n; index++) {
        if (values[index] < values[index - 1]) {
            return 0;
        }
    }
    return 1;
}

#endif
