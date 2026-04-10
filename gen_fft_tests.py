#!/usr/bin/env python3
"""Replace all 53 FFT stub tests with real tests in test_judge_missing.c."""

import re

TEST_FILE = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\test_judge_missing.c"

# Maps stub label → real test body
REPLACEMENTS = [
    # -------------------------------------------------------
    # fb_fft_next_fast_size
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_next_fast_size (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_next_fast_size is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_next_fast_size");\n'
        '    {\n'
        '        ASSERT_EQ_INT(8,  fb_fft_next_fast_size(5),  "next_fast_size(5)==8");\n'
        '        ASSERT_EQ_INT(8,  fb_fft_next_fast_size(8),  "next_fast_size(8)==8");\n'
        '        ASSERT_EQ_INT(16, fb_fft_next_fast_size(9),  "next_fast_size(9)==16");\n'
        '        ASSERT_EQ_INT(1,  fb_fft_next_fast_size(1),  "next_fast_size(1)==1");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_destroy
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_destroy (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_destroy is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_destroy");\n'
        '    {\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_1d(8, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_fft_plan_destroy(p); /* must not crash */\n'
        '        ASSERT_TRUE(1, "plan_destroy ok");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_set_normalise
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_set_normalise (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_set_normalise is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_set_normalise");\n'
        '    {\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_1d(8, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_status_t st = fb_fft_set_normalise(p, FB_FFT_NORMALISE_FULL);\n'
        '        ASSERT_EQ_INT(0, (int)st, "set_normalise ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2c_1d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2c_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2c_1d");\n'
        '    {\n'
        '        double _Complex in[4]  = {1.0+0.0*_Complex_I, 0, 0, 0};\n'
        '        double _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_1d(4, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        /* FFT of [1,0,0,0] => [1,1,1,1] */\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "out[0].re==1");\n'
        '        ASSERT_TRUE(fabs(creal(out[1]) - 1.0) < 1e-9, "out[1].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2c_1d_batch
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2c_1d_batch (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_1d_batch is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2c_1d_batch");\n'
        '    {\n'
        '        double _Complex in[8]  = {1,0,0,0, 1,0,0,0};\n'
        '        double _Complex out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_1d_batch(4, 2, in, 4, out, 4,\n'
        '                                                     FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "batch plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "batch[0][0].re==1");\n'
        '        ASSERT_TRUE(fabs(creal(out[4]) - 1.0) < 1e-9, "batch[1][0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2c_2d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2c_2d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_2d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2c_2d");\n'
        '    {\n'
        '        double _Complex in[4]  = {1,0,0,0};\n'
        '        double _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_2d(2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "2d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        /* 2D FFT of impulse => all 1s */\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "out[0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2c_3d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2c_3d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_3d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2c_3d");\n'
        '    {\n'
        '        double _Complex in[8]  = {1,0,0,0,0,0,0,0};\n'
        '        double _Complex out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_3d(2, 2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "3d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "out[0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2c_nd
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2c_nd (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_nd is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2c_nd");\n'
        '    {\n'
        '        double _Complex in[4]  = {1,0,0,0};\n'
        '        double _Complex out[4] = {0};\n'
        '        int szs[2] = {2,2};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_nd(2, szs, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "nd plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_r2c_1d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_r2c_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_r2c_1d");\n'
        '    {\n'
        '        double in[4]  = {1.0, 0.0, 0.0, 0.0};\n'
        '        double _Complex out[3] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_r2c_1d(4, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        /* R2C of [1,0,0,0] => [1,1,1] (one-sided spectrum == N/2+1=3) */\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "out[0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_r2c_2d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_r2c_2d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_2d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_r2c_2d");\n'
        '    {\n'
        '        double in[4]  = {1.0, 0.0, 0.0, 0.0};\n'
        '        double _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_r2c_2d(2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c 2d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_r2c_3d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_r2c_3d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_3d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_r2c_3d");\n'
        '    {\n'
        '        double in[8]  = {1, 0, 0, 0, 0, 0, 0, 0};\n'
        '        double _Complex out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_r2c_3d(2, 2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c 3d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_r2c_nd
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_r2c_nd (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_nd is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_r2c_nd");\n'
        '    {\n'
        '        double in[4]  = {1.0, 0, 0, 0};\n'
        '        double _Complex out[4] = {0};\n'
        '        int szs[2] = {2,2};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_r2c_nd(2, szs, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c nd plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2r_1d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2r_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2r_1d");\n'
        '    {\n'
        '        double _Complex in[3] = {1.0+0.0*_Complex_I, 1, 1};\n'
        '        double out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2r_1d(4, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2r_2d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2r_2d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_2d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2r_2d");\n'
        '    {\n'
        '        double _Complex in[4] = {1,1,1,1};\n'
        '        double out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2r_2d(2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r 2d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2r_3d
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2r_3d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_3d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2r_3d");\n'
        '    {\n'
        '        double _Complex in[8] = {1,1,1,1,1,1,1,1};\n'
        '        double out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2r_3d(2, 2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r 3d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_plan_c2r_nd
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_plan_c2r_nd (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_nd is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_plan_c2r_nd");\n'
        '    {\n'
        '        double _Complex in[4] = {1,1,1,1};\n'
        '        double out[4] = {0};\n'
        '        int szs[2] = {2,2};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2r_nd(2, szs, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r nd plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_execute  (plan already has data bound at creation)
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_execute (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_execute is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_execute");\n'
        '    {\n'
        '        double _Complex in[4]  = {1,0,0,0};\n'
        '        double _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_1d(4, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute returns 0");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "out[0]==1");\n'
        '        ASSERT_TRUE(fabs(creal(out[2]) - 1.0) < 1e-9, "out[2]==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_execute_c2c
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_execute_c2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_execute_c2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_execute_c2c");\n'
        '    {\n'
        '        double _Complex in[4]  = {2,0,0,0};\n'
        '        double _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2c_1d(4, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_fft_execute_c2c(p, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute_c2c ok");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 2.0) < 1e-9, "out[0]==2");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_execute_r2c
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_execute_r2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_execute_r2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_execute_r2c");\n'
        '    {\n'
        '        double in[4]  = {3.0, 0, 0, 0};\n'
        '        double _Complex out[3] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_r2c_1d(4, NULL, NULL, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_fft_execute_r2c(p, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute_r2c ok");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 3.0) < 1e-9, "DC==3");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_execute_c2r
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_execute_c2r (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_execute_c2r is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_execute_c2r");\n'
        '    {\n'
        '        /* Spectrum of [1,0,0,0] real is [1,1,1] (one-sided, N/2+1) */\n'
        '        double _Complex in[3] = {1.0+0.0*_Complex_I, 1, 1};\n'
        '        double out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_fft_plan_c2r_1d(4, NULL, NULL, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_fft_execute_c2r(p, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute_c2r ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_c2c_1d  (plan-free convenience)
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_c2c_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_c2c_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_c2c_1d");\n'
        '    {\n'
        '        /* Round-trip: FFT then IFFT (normalised) => original */\n'
        '        double _Complex sig[4] = {1.0+0.0*_Complex_I, 2, 3, 4};\n'
        '        fb_status_t st = fb_fft_c2c_1d(4, sig, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);\n'
        '        ASSERT_EQ_INT(0, (int)st, "forward ok");\n'
        '        st = fb_fft_c2c_1d(4, sig, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);\n'
        '        ASSERT_EQ_INT(0, (int)st, "backward ok");\n'
        '        ASSERT_TRUE(fabs(creal(sig[0]) - 1.0) < 1e-9, "round-trip[0]==1");\n'
        '        ASSERT_TRUE(fabs(creal(sig[1]) - 2.0) < 1e-9, "round-trip[1]==2");\n'
        '        ASSERT_TRUE(fabs(creal(sig[2]) - 3.0) < 1e-9, "round-trip[2]==3");\n'
        '        ASSERT_TRUE(fabs(creal(sig[3]) - 4.0) < 1e-9, "round-trip[3]==4");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_power_spectrum
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_power_spectrum (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_power_spectrum is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_power_spectrum");\n'
        '    {\n'
        '        /* Impulse [1,0,0,0] => flat power spectrum [1,1,1] */\n'
        '        double x[4] = {1.0, 0, 0, 0};\n'
        '        double pwr[3] = {0}; /* N/2+1 = 3 */\n'
        '        fb_status_t st = fb_fft_power_spectrum(4, x, pwr);\n'
        '        ASSERT_EQ_INT(0, (int)st, "power_spectrum ok");\n'
        '        ASSERT_TRUE(fabs(pwr[0] - 1.0) < 1e-9, "pwr[0]==1");\n'
        '        ASSERT_TRUE(fabs(pwr[1] - 1.0) < 1e-9, "pwr[1]==1");\n'
        '        ASSERT_TRUE(fabs(pwr[2] - 1.0) < 1e-9, "pwr[2]==1");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_autocorrelation
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_autocorrelation (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_autocorrelation is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_autocorrelation");\n'
        '    {\n'
        '        /* Autocorrelation of [1,0,0,0] => [1,0,0,0] */\n'
        '        double x[4] = {1.0, 0, 0, 0};\n'
        '        double ac[4] = {0};\n'
        '        fb_status_t st = fb_fft_autocorrelation(4, x, ac);\n'
        '        ASSERT_EQ_INT(0, (int)st, "autocorrelation ok");\n'
        '        ASSERT_TRUE(fabs(ac[0] - 1.0) < 1e-9, "ac[0]==1");\n'
        '        ASSERT_TRUE(fabs(ac[1]) < 1e-9, "ac[1]==0");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_cross_correlation
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_cross_correlation (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_cross_correlation is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_cross_correlation");\n'
        '    {\n'
        '        double x[4] = {1.0, 0, 0, 0};\n'
        '        double y[4] = {1.0, 0, 0, 0};\n'
        '        double cc[4] = {0};\n'
        '        fb_status_t st = fb_fft_cross_correlation(4, x, y, cc);\n'
        '        ASSERT_EQ_INT(0, (int)st, "cross_correlation ok");\n'
        '        ASSERT_TRUE(fabs(cc[0] - 1.0) < 1e-9, "cc[0]==1");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_convolve
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_convolve (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_convolve is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_convolve");\n'
        '    {\n'
        '        /* Convolution with impulse [1,0,0,0] => identity: y == h */\n'
        '        double x[4] = {1.0, 2.0, 3.0, 4.0};\n'
        '        double h[4] = {1.0, 0, 0, 0};\n'
        '        double y[4] = {0};\n'
        '        fb_status_t st = fb_fft_convolve(4, x, 4, h, y);\n'
        '        ASSERT_EQ_INT(0, (int)st, "convolve ok");\n'
        '        ASSERT_TRUE(fabs(y[0] - 1.0) < 1e-9, "y[0]==1");\n'
        '        ASSERT_TRUE(fabs(y[1] - 2.0) < 1e-9, "y[1]==2");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_bluestein_c2c  (in-place: inout, dir, norm)
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_bluestein_c2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_bluestein_c2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_bluestein_c2c");\n'
        '    {\n'
        '        /* Size-3 in-place DFT of [1,0,0] => [1,1,1] */\n'
        '        double _Complex inout[3] = {1.0+0.0*_Complex_I, 0.0+0.0*_Complex_I, 0.0+0.0*_Complex_I};\n'
        '        fb_status_t st = fb_fft_bluestein_c2c(3, inout, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);\n'
        '        ASSERT_EQ_INT(0, (int)st, "bluestein_c2c ok");\n'
        '        ASSERT_TRUE(fabs(creal(inout[0]) - 1.0) < 1e-9, "out[0].re==1");\n'
        '        ASSERT_TRUE(fabs(creal(inout[1]) - 1.0) < 1e-9, "out[1].re==1");\n'
        '        ASSERT_TRUE(fabs(creal(inout[2]) - 1.0) < 1e-9, "out[2].re==1");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_bluestein_r2c
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_bluestein_r2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_bluestein_r2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_bluestein_r2c");\n'
        '    {\n'
        '        /* Size-3 R2C of [1,0,0]: DC = 1, bins 1&2 real part = 1 */\n'
        '        double in[3]  = {1.0, 0, 0};\n'
        '        double _Complex out[3] = {0};\n'
        '        fb_status_t st = fb_fft_bluestein_r2c(3, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "bluestein_r2c ok");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "DC==1");\n'
        '    }'
    ),

    # -------------------------------------------------------
    # fb_fft_chirpz
    # -------------------------------------------------------
    (
        'TEST_CASE("fb_fft_chirpz (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_fft_chirpz is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_fft_chirpz");\n'
        '    {\n'
        '        /* w = e^{-2πi/4}, chirp-Z of [1,0,0,0] gives [1,1,1,1] */\n'
        '        double _Complex w = cexp(MAKE_CDOUBLE(0.0, -2.0*3.14159265358979323846/4.0));\n'
        '        double _Complex in[4]  = {1,0,0,0};\n'
        '        double _Complex out[4] = {0};\n'
        '        fb_status_t st = fb_fft_chirpz(4, 4, w, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "chirpz ok");\n'
        '        ASSERT_TRUE(fabs(creal(out[0]) - 1.0) < 1e-9, "out[0]==1");\n'
        '        ASSERT_TRUE(fabs(creal(out[1]) - 1.0) < 1e-9, "out[1]==1");\n'
        '    }'
    ),

    # ========================
    # Single-precision (ffts_)
    # ========================

    # fb_ffts_plan_c2c_1d
    (
        'TEST_CASE("fb_ffts_plan_c2c_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2c_1d");\n'
        '    {\n'
        '        float _Complex in[4]  = {1.f+0.f*_Complex_I, 0, 0, 0};\n'
        '        float _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2c_1d(4, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "out[0].re==1");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[1]) - 1.f) < 1e-5f, "out[1].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2c_1d_batch
    (
        'TEST_CASE("fb_ffts_plan_c2c_1d_batch (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_1d_batch is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2c_1d_batch");\n'
        '    {\n'
        '        float _Complex in[8]  = {1,0,0,0, 1,0,0,0};\n'
        '        float _Complex out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2c_1d_batch(4, 2, in, 4, out, 4,\n'
        '                                                      FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "batch plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "batch[0][0].re==1");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[4]) - 1.f) < 1e-5f, "batch[1][0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2c_2d
    (
        'TEST_CASE("fb_ffts_plan_c2c_2d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_2d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2c_2d");\n'
        '    {\n'
        '        float _Complex in[4]  = {1,0,0,0};\n'
        '        float _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2c_2d(2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "out[0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2c_3d
    (
        'TEST_CASE("fb_ffts_plan_c2c_3d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_3d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2c_3d");\n'
        '    {\n'
        '        float _Complex in[8]  = {1,0,0,0,0,0,0,0};\n'
        '        float _Complex out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2c_3d(2, 2, 2, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "out[0].re==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2c_nd
    (
        'TEST_CASE("fb_ffts_plan_c2c_nd (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_nd is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2c_nd");\n'
        '    {\n'
        '        float _Complex in[4]  = {1,0,0,0};\n'
        '        float _Complex out[4] = {0};\n'
        '        int szs[2] = {2,2};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2c_nd(2, szs, in, out, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_r2c_1d
    (
        'TEST_CASE("fb_ffts_plan_r2c_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_r2c_1d");\n'
        '    {\n'
        '        float in[4]  = {1.f, 0, 0, 0};\n'
        '        float _Complex out[3] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_r2c_1d(4, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "DC==1");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_r2c_1d_batch
    (
        'TEST_CASE("fb_ffts_plan_r2c_1d_batch (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_1d_batch is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_r2c_1d_batch");\n'
        '    {\n'
        '        float in[8]  = {1,0,0,0, 1,0,0,0};\n'
        '        float _Complex out[6] = {0}; /* batch=2 * (N/2+1)=3 */\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_r2c_1d_batch(4, 2, in, 4, out, 3, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c batch plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_r2c_2d
    (
        'TEST_CASE("fb_ffts_plan_r2c_2d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_2d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_r2c_2d");\n'
        '    {\n'
        '        float in[4]  = {1.f, 0, 0, 0};\n'
        '        float _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_r2c_2d(2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c 2d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_r2c_3d
    (
        'TEST_CASE("fb_ffts_plan_r2c_3d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_3d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_r2c_3d");\n'
        '    {\n'
        '        float in[8]  = {1,0,0,0,0,0,0,0};\n'
        '        float _Complex out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_r2c_3d(2, 2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c 3d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_r2c_nd
    (
        'TEST_CASE("fb_ffts_plan_r2c_nd (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_nd is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_r2c_nd");\n'
        '    {\n'
        '        float in[4]  = {1.f, 0, 0, 0};\n'
        '        float _Complex out[4] = {0};\n'
        '        int szs[2] = {2,2};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_r2c_nd(2, szs, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "r2c nd plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2r_1d
    (
        'TEST_CASE("fb_ffts_plan_c2r_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2r_1d");\n'
        '    {\n'
        '        float _Complex in[3] = {1.f+0.f*_Complex_I, 1, 1};\n'
        '        float out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2r_1d(4, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2r_2d
    (
        'TEST_CASE("fb_ffts_plan_c2r_2d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_2d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2r_2d");\n'
        '    {\n'
        '        float _Complex in[4] = {1,1,1,1};\n'
        '        float out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2r_2d(2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r 2d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2r_3d
    (
        'TEST_CASE("fb_ffts_plan_c2r_3d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_3d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2r_3d");\n'
        '    {\n'
        '        float _Complex in[8] = {1,1,1,1,1,1,1,1};\n'
        '        float out[8] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2r_3d(2, 2, 2, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r 3d plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_plan_c2r_nd
    (
        'TEST_CASE("fb_ffts_plan_c2r_nd (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_nd is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_plan_c2r_nd");\n'
        '    {\n'
        '        float _Complex in[4] = {1,1,1,1};\n'
        '        float out[4] = {0};\n'
        '        int szs[2] = {2,2};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2r_nd(2, szs, in, out, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "c2r nd plan created");\n'
        '        fb_status_t st = fb_fft_execute(p);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_execute_c2c
    (
        'TEST_CASE("fb_ffts_execute_c2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_execute_c2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_execute_c2c");\n'
        '    {\n'
        '        float _Complex in[4]  = {2.f+0.f*_Complex_I, 0, 0, 0};\n'
        '        float _Complex out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2c_1d(4, NULL, NULL, FB_FFT_FORWARD, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_ffts_execute_c2c(p, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute_c2c ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 2.f) < 1e-5f, "out[0]==2");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_execute_r2c
    (
        'TEST_CASE("fb_ffts_execute_r2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_execute_r2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_execute_r2c");\n'
        '    {\n'
        '        float in[4]  = {3.f, 0, 0, 0};\n'
        '        float _Complex out[3] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_r2c_1d(4, NULL, NULL, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_ffts_execute_r2c(p, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute_r2c ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 3.f) < 1e-5f, "DC==3");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_execute_c2r
    (
        'TEST_CASE("fb_ffts_execute_c2r (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_execute_c2r is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_execute_c2r");\n'
        '    {\n'
        '        float _Complex in[3] = {1.f+0.f*_Complex_I, 1, 1};\n'
        '        float out[4] = {0};\n'
        '        fb_fft_plan_t *p = fb_ffts_plan_c2r_1d(4, NULL, NULL, FB_FFT_ESTIMATE);\n'
        '        ASSERT_TRUE(p != NULL, "plan ok");\n'
        '        fb_status_t st = fb_ffts_execute_c2r(p, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "execute_c2r ok");\n'
        '        fb_fft_plan_destroy(p);\n'
        '    }'
    ),

    # fb_ffts_c2c_1d  (plan-free)
    (
        'TEST_CASE("fb_ffts_c2c_1d (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_c2c_1d is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_c2c_1d");\n'
        '    {\n'
        '        float _Complex sig[4] = {1.f+0.f*_Complex_I, 2.f, 3.f, 4.f};\n'
        '        fb_status_t st = fb_ffts_c2c_1d(4, sig, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);\n'
        '        ASSERT_EQ_INT(0, (int)st, "forward ok");\n'
        '        st = fb_ffts_c2c_1d(4, sig, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);\n'
        '        ASSERT_EQ_INT(0, (int)st, "backward ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(sig[0]) - 1.f) < 1e-5f, "round-trip[0]==1");\n'
        '        ASSERT_TRUE(fabsf(crealf(sig[1]) - 2.f) < 1e-5f, "round-trip[1]==2");\n'
        '        ASSERT_TRUE(fabsf(crealf(sig[2]) - 3.f) < 1e-5f, "round-trip[2]==3");\n'
        '        ASSERT_TRUE(fabsf(crealf(sig[3]) - 4.f) < 1e-5f, "round-trip[3]==4");\n'
        '    }'
    ),

    # fb_ffts_power_spectrum
    (
        'TEST_CASE("fb_ffts_power_spectrum (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_power_spectrum is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_power_spectrum");\n'
        '    {\n'
        '        float x[4] = {1.f, 0, 0, 0};\n'
        '        float pwr[3] = {0};\n'
        '        fb_status_t st = fb_ffts_power_spectrum(4, x, pwr);\n'
        '        ASSERT_EQ_INT(0, (int)st, "power_spectrum ok");\n'
        '        ASSERT_TRUE(fabsf(pwr[0] - 1.f) < 1e-5f, "pwr[0]==1");\n'
        '        ASSERT_TRUE(fabsf(pwr[1] - 1.f) < 1e-5f, "pwr[1]==1");\n'
        '        ASSERT_TRUE(fabsf(pwr[2] - 1.f) < 1e-5f, "pwr[2]==1");\n'
        '    }'
    ),

    # fb_ffts_autocorrelation
    (
        'TEST_CASE("fb_ffts_autocorrelation (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_autocorrelation is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_autocorrelation");\n'
        '    {\n'
        '        float x[4] = {1.f, 0, 0, 0};\n'
        '        float ac[4] = {0};\n'
        '        fb_status_t st = fb_ffts_autocorrelation(4, x, ac);\n'
        '        ASSERT_EQ_INT(0, (int)st, "autocorrelation ok");\n'
        '        ASSERT_TRUE(fabsf(ac[0] - 1.f) < 1e-5f, "ac[0]==1");\n'
        '        ASSERT_TRUE(fabsf(ac[1]) < 1e-5f, "ac[1]==0");\n'
        '    }'
    ),

    # fb_ffts_cross_correlation
    (
        'TEST_CASE("fb_ffts_cross_correlation (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_cross_correlation is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_cross_correlation");\n'
        '    {\n'
        '        float x[4] = {1.f, 0, 0, 0};\n'
        '        float y[4] = {1.f, 0, 0, 0};\n'
        '        float cc[4] = {0};\n'
        '        fb_status_t st = fb_ffts_cross_correlation(4, x, y, cc);\n'
        '        ASSERT_EQ_INT(0, (int)st, "cross_correlation ok");\n'
        '        ASSERT_TRUE(fabsf(cc[0] - 1.f) < 1e-5f, "cc[0]==1");\n'
        '    }'
    ),

    # fb_ffts_convolve
    (
        'TEST_CASE("fb_ffts_convolve (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_convolve is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_convolve");\n'
        '    {\n'
        '        float x[4] = {1.f, 2.f, 3.f, 4.f};\n'
        '        float h[4] = {1.f, 0, 0, 0};\n'
        '        float y[4] = {0};\n'
        '        fb_status_t st = fb_ffts_convolve(4, x, 4, h, y);\n'
        '        ASSERT_EQ_INT(0, (int)st, "convolve ok");\n'
        '        ASSERT_TRUE(fabsf(y[0] - 1.f) < 1e-5f, "y[0]==1");\n'
        '        ASSERT_TRUE(fabsf(y[1] - 2.f) < 1e-5f, "y[1]==2");\n'
        '    }'
    ),

    # fb_ffts_bluestein_c2c  (in-place)
    (
        'TEST_CASE("fb_ffts_bluestein_c2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_bluestein_c2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_bluestein_c2c");\n'
        '    {\n'
        '        float _Complex inout[3] = {1.f+0.f*_Complex_I, 0.f+0.f*_Complex_I, 0.f+0.f*_Complex_I};\n'
        '        fb_status_t st = fb_ffts_bluestein_c2c(3, inout, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);\n'
        '        ASSERT_EQ_INT(0, (int)st, "bluestein_c2c ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(inout[0]) - 1.f) < 1e-5f, "out[0]==1");\n'
        '        ASSERT_TRUE(fabsf(crealf(inout[1]) - 1.f) < 1e-5f, "out[1]==1");\n'
        '    }'
    ),

    # fb_ffts_bluestein_r2c
    (
        'TEST_CASE("fb_ffts_bluestein_r2c (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_bluestein_r2c is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_bluestein_r2c");\n'
        '    {\n'
        '        float in[3]  = {1.f, 0, 0};\n'
        '        float _Complex out[3] = {0};\n'
        '        fb_status_t st = fb_ffts_bluestein_r2c(3, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "bluestein_r2c ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "DC==1");\n'
        '    }'
    ),

    # fb_ffts_chirpz
    (
        'TEST_CASE("fb_ffts_chirpz (unimplemented)");\n'
        '    {\n'
        '        int info = -1;\n'
        '        ASSERT_EQ_INT(0, info, "fb_ffts_chirpz is unimplemented");\n'
        '    }',
        'TEST_CASE("fb_ffts_chirpz");\n'
        '    {\n'
        '        float _Complex w = cexpf(MAKE_CFLOAT(0.f, -2.f*3.14159265f/4.f));\n'
        '        float _Complex in[4]  = {1.f,0,0,0};\n'
        '        float _Complex out[4] = {0};\n'
        '        fb_status_t st = fb_ffts_chirpz(4, 4, w, in, out);\n'
        '        ASSERT_EQ_INT(0, (int)st, "chirpz ok");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[0]) - 1.f) < 1e-5f, "out[0]==1");\n'
        '        ASSERT_TRUE(fabsf(crealf(out[1]) - 1.f) < 1e-4f, "out[1]==1");\n'
        '    }'
    ),
]

def main():
    with open(TEST_FILE, 'r', encoding='utf-8') as f:
        src = f.read()

    # Add fb_fft.h include after fb_parallel.h
    fft_include = '#include <fb_fft.h>'
    if fft_include not in src:
        src = src.replace('#include <fb_parallel.h>', '#include <fb_parallel.h>\n#include <fb_fft.h>')
        print("added fb_fft.h include")
    else:
        print("fb_fft.h include already present")

    replaced = 0
    for old, new in REPLACEMENTS:
        if old in src:
            src = src.replace(old, new, 1)
            # extract test name from first line of new
            name = new.split('"')[1]
            print(f"replaced {name}")
            replaced += 1
        else:
            # Try to find it with different whitespace
            name_match = old.split('"')[1] if '"' in old else old[:40]
            print(f"WARNING: could not find stub for '{name_match}'")

    with open(TEST_FILE, 'w', encoding='utf-8') as f:
        f.write(src)

    print(f"\nDone. Replaced {replaced}/{len(REPLACEMENTS)} stubs.")

if __name__ == '__main__':
    main()
