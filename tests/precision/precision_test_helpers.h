#ifndef PRECISION_TEST_HELPERS_H
#define PRECISION_TEST_HELPERS_H

#include "faster-blaster/precision_config.h"
#include "faster-blaster/precision_dispatch.h"
#include "faster-blaster/precision_types.h"
#include "test_common.h"

#include <string.h>

size_t fb_precision_size(fb_precision_t prec);
fb_precision_t fb_precision_base(fb_precision_t prec);
int fb_precision_is_gmp_mpfr_enabled(void);

static inline void fail_message(const char *message) {
	fprintf(stderr, "  FAIL: %s\n", message);
	global_stats.failed_tests++;
	global_stats.total_tests++;
}

#endif

