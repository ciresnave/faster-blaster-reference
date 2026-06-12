#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_train_test_split_partitions_without_shuffle(void) {
    TEST_CASE("fb_train_test_split partitions data and labels without shuffle");

    const float data[5] = {10.0f, 20.0f, 30.0f, 40.0f, 50.0f};
    const float labels[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
    const float expected_train_data[3] = {10.0f, 20.0f, 30.0f};
    const float expected_test_data[2] = {40.0f, 50.0f};
    const float expected_train_labels[3] = {1.0f, 2.0f, 3.0f};
    const float expected_test_labels[2] = {4.0f, 5.0f};
    float train_data[3] = {0.0f, 0.0f, 0.0f};
    float test_data[2] = {0.0f, 0.0f};
    float train_labels[3] = {0.0f, 0.0f, 0.0f};
    float test_labels[2] = {0.0f, 0.0f};
    int n_train = 0;
    int n_test = 0;

    fb_status_t status = fb_train_test_split(data, labels, 5, 0.4f, 0,
                                             train_data, test_data,
                                             train_labels, test_labels,
                                             &n_train, &n_test);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_train_test_split no-shuffle status");
    ASSERT_EQ_INT(n_train, 3, "fb_train_test_split no-shuffle train count");
    ASSERT_EQ_INT(n_test, 2, "fb_train_test_split no-shuffle test count");
    assert_float_array_close(train_data, expected_train_data, 3, 1e-6f, "fb_train_test_split no-shuffle train data");
    assert_float_array_close(test_data, expected_test_data, 2, 1e-6f, "fb_train_test_split no-shuffle test data");
    assert_float_array_close(train_labels, expected_train_labels, 3, 1e-6f, "fb_train_test_split no-shuffle train labels");
    assert_float_array_close(test_labels, expected_test_labels, 2, 1e-6f, "fb_train_test_split no-shuffle test labels");
}

static void test_fb_train_test_split_uses_deterministic_shuffle(void) {
    TEST_CASE("fb_train_test_split uses the current deterministic shuffle order");

    const float data[5] = {10.0f, 20.0f, 30.0f, 40.0f, 50.0f};
    const float labels[5] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f};
    const float expected_train_data[3] = {50.0f, 40.0f, 30.0f};
    const float expected_test_data[2] = {20.0f, 10.0f};
    const float expected_train_labels[3] = {5.0f, 4.0f, 3.0f};
    const float expected_test_labels[2] = {2.0f, 1.0f};
    float train_data[3] = {0.0f, 0.0f, 0.0f};
    float test_data[2] = {0.0f, 0.0f};
    float train_labels[3] = {0.0f, 0.0f, 0.0f};
    float test_labels[2] = {0.0f, 0.0f};
    int n_train = 0;
    int n_test = 0;

    fb_status_t status = fb_train_test_split(data, labels, 5, 0.4f, 1,
                                             train_data, test_data,
                                             train_labels, test_labels,
                                             &n_train, &n_test);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_train_test_split shuffle status");
    ASSERT_EQ_INT(n_train, 3, "fb_train_test_split shuffle train count");
    ASSERT_EQ_INT(n_test, 2, "fb_train_test_split shuffle test count");
    assert_float_array_close(train_data, expected_train_data, 3, 1e-6f, "fb_train_test_split shuffle train data");
    assert_float_array_close(test_data, expected_test_data, 2, 1e-6f, "fb_train_test_split shuffle test data");
    assert_float_array_close(train_labels, expected_train_labels, 3, 1e-6f, "fb_train_test_split shuffle train labels");
    assert_float_array_close(test_labels, expected_test_labels, 2, 1e-6f, "fb_train_test_split shuffle test labels");
}

static void test_fb_train_test_split_rounds_and_clamps_test_count(void) {
    TEST_CASE("fb_train_test_split rounds and clamps the requested test size");

    const float data[3] = {7.0f, 8.0f, 9.0f};
    int n_train = 0;
    int n_test = 0;

    fb_status_t status = fb_train_test_split(data, NULL, 3, 0.95f, 0,
                                             NULL, NULL, NULL, NULL,
                                             &n_train, &n_test);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_train_test_split rounded-clamped status");
    ASSERT_EQ_INT(n_train, 1, "fb_train_test_split rounded-clamped train count");
    ASSERT_EQ_INT(n_test, 2, "fb_train_test_split rounded-clamped test count");
}

static void test_fb_train_test_split_invalid_args(void) {
    TEST_CASE("fb_train_test_split rejects invalid arguments");

    const float data[2] = {1.0f, 2.0f};
    int n_train = 0;
    int n_test = 0;

    ASSERT_EQ_INT((int)fb_train_test_split(NULL, NULL, 2, 0.5f, 0,
                                           NULL, NULL, NULL, NULL,
                                           &n_train, &n_test),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_train_test_split rejects null data");
    ASSERT_EQ_INT((int)fb_train_test_split(data, NULL, 2, 0.5f, 0,
                                           NULL, NULL, NULL, NULL,
                                           NULL, &n_test),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_train_test_split rejects null train count");
    ASSERT_EQ_INT((int)fb_train_test_split(data, NULL, 2, 0.5f, 0,
                                           NULL, NULL, NULL, NULL,
                                           &n_train, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_train_test_split rejects null test count");
    ASSERT_EQ_INT((int)fb_train_test_split(data, NULL, 0, 0.5f, 0,
                                           NULL, NULL, NULL, NULL,
                                           &n_train, &n_test),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_train_test_split rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_train_test_split(data, NULL, 2, 0.0f, 0,
                                           NULL, NULL, NULL, NULL,
                                           &n_train, &n_test),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_train_test_split rejects zero test size");
    ASSERT_EQ_INT((int)fb_train_test_split(data, NULL, 2, 1.0f, 0,
                                           NULL, NULL, NULL, NULL,
                                           &n_train, &n_test),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_train_test_split rejects full test size");
}

int main(void) {
    TEST_SUITE("fb_train_test_split basic");
    reset_test_stats();

    test_fb_train_test_split_partitions_without_shuffle();
    test_fb_train_test_split_uses_deterministic_shuffle();
    test_fb_train_test_split_rounds_and_clamps_test_count();
    test_fb_train_test_split_invalid_args();

    print_test_summary("fb_train_test_split basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}