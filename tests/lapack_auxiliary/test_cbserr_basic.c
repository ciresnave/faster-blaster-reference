/* Test for cbserr_ - smoke test */
#include "../test_common.h"
#include <io.h>
#include <stdlib.h>

extern void cbserr_(char *srname, int *info);

static void capture_cbserr_sequence(char *buffer, size_t buffer_size) {
    char path[L_tmpnam];
    FILE *capture = NULL;
    FILE *redirected = NULL;
    int saved_stderr_fd;
    size_t bytes_read;
    errno_t open_error;
    char neg_name[] = "CFOO";
    char pos_name[] = "CBAR";
    char quiet_name[] = "CQUIET";
    int neg_info = -3;
    int pos_info = 5;
    int zero_info = 0;

    if (buffer_size == 0) {
        return;
    }
    buffer[0] = '\0';

    if (tmpnam_s(path, sizeof(path)) != 0) {
        ASSERT_TRUE(0, "create temp path");
        return;
    }

    saved_stderr_fd = _dup(_fileno(stderr));
    ASSERT_TRUE(saved_stderr_fd >= 0, "duplicate stderr fd");
    if (saved_stderr_fd < 0) {
        return;
    }

    fflush(stderr);
    ASSERT_TRUE(freopen_s(&redirected, path, "w+", stderr) == 0, "redirect stderr");
    if (redirected == NULL) {
        _close(saved_stderr_fd);
        remove(path);
        return;
    }

    cbserr_(neg_name, &neg_info);
    cbserr_(pos_name, &pos_info);
    cbserr_(quiet_name, &zero_info);
    cbserr_(NULL, &neg_info);
    cbserr_(quiet_name, NULL);
    fflush(stderr);
    _dup2(saved_stderr_fd, _fileno(stderr));
    _close(saved_stderr_fd);

    open_error = fopen_s(&capture, path, "rb");
    ASSERT_TRUE(open_error == 0 && capture != NULL, "open captured stderr");
    if (capture == NULL) {
        remove(path);
        return;
    }

    if (fseek(capture, 0L, SEEK_SET) != 0) {
        fclose(capture);
        remove(path);
        return;
    }

    bytes_read = fread(buffer, 1, buffer_size - 1, capture);
    buffer[bytes_read] = '\0';
    fclose(capture);
    remove(path);
}

static void test_cbserr_basic(void) {
    TEST_SUITE("cbserr_ basic");

    TEST_CASE("prints messages for nonzero info and stays silent otherwise");
    {
        char output[256];

        capture_cbserr_sequence(output, sizeof(output));

        ASSERT_TRUE(strstr(output, "** On entry to CFOO, parameter number 3 had an illegal value") != NULL,
                    "negative info message");
        ASSERT_TRUE(strstr(output, "** CBAR returned INFO = 5") != NULL, "positive info message");
        ASSERT_TRUE(strstr(output, "CQUIET") == NULL, "zero info prints nothing");
    }
}

int main(void) {
    srand(42);
    test_cbserr_basic();
    print_test_summary("cbserr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
