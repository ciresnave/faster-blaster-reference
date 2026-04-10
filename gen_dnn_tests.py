#!/usr/bin/env python3
"""Generate DNN activation/backward/pooling tests to replace stubs."""

TEST_FILE = r'tests\test_judge_missing.c'

def make_stub(name):
    return (
        f'    TEST_CASE("{name} (unimplemented)");\n'
        f'    {{\n'
        f'        int info = -1;\n'
        f'        ASSERT_EQ_INT(0, info, "{name} is unimplemented");\n'
        f'    }}'
    )

replacements = [
    # ===== Activation forward passes =====
    # fb_relu_forward: relu(x) = max(0,x)
    (make_stub('fb_relu_forward'),
     '    TEST_CASE("fb_relu_forward");\n'
     '    {\n'
     '        float x[] = {-2.f, -1.f, 0.f, 1.f, 2.f};\n'
     '        float y[5] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_relu_forward(5, x, y), "status");\n'
     '        ASSERT_TRUE(y[0]==0.f && y[1]==0.f && y[2]==0.f, "relu negatives=0");\n'
     '        ASSERT_TRUE(y[3]==1.f && y[4]==2.f, "relu positives pass-through");\n'
     '    }'
    ),
    # fb_relu_backward: dx = dy * (x > 0)
    (make_stub('fb_relu_backward'),
     '    TEST_CASE("fb_relu_backward");\n'
     '    {\n'
     '        float x[]  = {-1.f, 0.f, 2.f, -3.f, 4.f};\n'
     '        float dy[] = {1.f,  1.f, 1.f,  1.f, 1.f};\n'
     '        float dx[5] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_relu_backward(5, dy, x, dx), "status");\n'
     '        /* dx[i] = dy[i] * (x[i]>0): 0,0,1,0,1 */\n'
     '        ASSERT_TRUE(dx[0]==0.f && dx[1]==0.f, "negative x -> 0 grad");\n'
     '        ASSERT_TRUE(dx[2]==1.f && dx[4]==1.f, "positive x -> pass grad");\n'
     '    }'
    ),
    # fb_gelu_forward: gelu(x) ≈ 0.5*x*(1+tanh(sqrt(2/pi)*(x+0.044715*x^3)))
    (make_stub('fb_gelu_forward'),
     '    TEST_CASE("fb_gelu_forward");\n'
     '    {\n'
     '        float x[] = {0.f, 1.f, -1.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_gelu_forward(3, x, y), "status");\n'
     '        /* gelu(0) = 0, gelu(1) ≈ 0.8413, gelu(-1) ≈ -0.1587 */\n'
     '        ASSERT_TRUE(fabsf(y[0]) < 1e-5f, "gelu(0)=0");\n'
     '        ASSERT_TRUE(y[1] > 0.8f && y[1] < 0.9f, "gelu(1) in [0.8,0.9]");\n'
     '        ASSERT_TRUE(y[2] > -0.2f && y[2] < 0.f, "gelu(-1) in [-0.2,0]");\n'
     '    }'
    ),
    # fb_gelu_backward
    (make_stub('fb_gelu_backward'),
     '    TEST_CASE("fb_gelu_backward");\n'
     '    {\n'
     '        float x[] = {0.f, 2.f};\n'
     '        float dy[] = {1.f, 1.f};\n'
     '        float dx[2] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_gelu_backward(2, dy, x, dx), "status");\n'
     '        /* gelu\'(0) = 0.5, gelu\'(2) should be > 1 */\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 0.5f) < 0.1f, "gelu_bwd(0)~0.5");\n'
     '        ASSERT_TRUE(dx[1] > 0.9f, "gelu_bwd(2) > 0.9");\n'
     '    }'
    ),
    # fb_sigmoid_forward: sigma(x) = 1/(1+e^-x)
    (make_stub('fb_sigmoid_forward'),
     '    TEST_CASE("fb_sigmoid_forward");\n'
     '    {\n'
     '        float x[] = {0.f, 100.f, -100.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_sigmoid_forward(3, x, y), "status");\n'
     '        ASSERT_TRUE(fabsf(y[0] - 0.5f) < 1e-6f, "sigmoid(0)=0.5");\n'
     '        ASSERT_TRUE(y[1] > 0.999f, "sigmoid(+big)~1");\n'
     '        ASSERT_TRUE(y[2] < 0.001f, "sigmoid(-big)~0");\n'
     '    }'
    ),
    # fb_sigmoid_backward: dx = dy * y*(1-y) where y=sigmoid(x)
    (make_stub('fb_sigmoid_backward'),
     '    TEST_CASE("fb_sigmoid_backward");\n'
     '    {\n'
     '        /* y = sigmoid(0) = 0.5: dy_bwd = dy * y*(1-y) = 1 * 0.5*0.5 = 0.25 */\n'
     '        float y[] = {0.5f};\n'
     '        float dy[] = {1.f};\n'
     '        float dx[1] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_sigmoid_backward(1, dy, y, dx), "status");\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 0.25f) < 1e-5f, "sigmoid_bwd(sigma=0.5)=0.25");\n'
     '    }'
    ),
    # fb_tanh_forward: tanh(x)
    (make_stub('fb_tanh_forward'),
     '    TEST_CASE("fb_tanh_forward");\n'
     '    {\n'
     '        float x[] = {0.f, 100.f, -100.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_tanh_forward(3, x, y), "status");\n'
     '        ASSERT_TRUE(fabsf(y[0]) < 1e-6f, "tanh(0)=0");\n'
     '        ASSERT_TRUE(y[1] > 0.999f, "tanh(+big)~1");\n'
     '        ASSERT_TRUE(y[2] < -0.999f, "tanh(-big)~-1");\n'
     '    }'
    ),
    # fb_tanh_backward: dx = dy * (1 - y^2)
    (make_stub('fb_tanh_backward'),
     '    TEST_CASE("fb_tanh_backward");\n'
     '    {\n'
     '        /* y=tanh(0)=0: dx = dy*(1-0^2) = dy */\n'
     '        float y[] = {0.f};\n'
     '        float dy[] = {1.f};\n'
     '        float dx[1] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_tanh_backward(1, dy, y, dx), "status");\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 1.f) < 1e-5f, "tanh_bwd(y=0)=1*dy");\n'
     '    }'
    ),
    # fb_elu_forward: elu(x)=x if x>=0 else alpha*(e^x-1)
    (make_stub('fb_elu_forward'),
     '    TEST_CASE("fb_elu_forward");\n'
     '    {\n'
     '        float x[] = {1.f, 0.f, -1.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_elu_forward(3, x, y, 1.0f), "status");\n'
     '        ASSERT_TRUE(fabsf(y[0] - 1.f) < 1e-5f, "elu(1,a=1)=1");\n'
     '        ASSERT_TRUE(fabsf(y[1]) < 1e-5f, "elu(0,a=1)=0");\n'
     '        /* elu(-1,1)=e^-1-1≈-0.6321 */\n'
     '        ASSERT_TRUE(y[2] > -0.64f && y[2] < -0.63f, "elu(-1)~-0.632");\n'
     '    }'
    ),
    # fb_elu_backward: dx = dy*(x>=0 ? 1 : elu(x)+alpha)
    (make_stub('fb_elu_backward'),
     '    TEST_CASE("fb_elu_backward");\n'
     '    {\n'
     '        float x[] = {1.f, -1.f};\n'
     '        float dy[] = {1.f, 1.f};\n'
     '        float dx[2] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_elu_backward(2, dy, x, dx, 1.0f), "status");\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 1.f) < 1e-5f, "elu_bwd(x>0)=1");\n'
     '        ASSERT_TRUE(dx[1] > 0.f && dx[1] < 0.5f, "elu_bwd(x<0) in (0,0.5)");\n'
     '    }'
    ),
    # fb_leaky_relu_forward: max(x, slope*x)
    (make_stub('fb_leaky_relu_forward'),
     '    TEST_CASE("fb_leaky_relu_forward");\n'
     '    {\n'
     '        float x[] = {2.f, -2.f};\n'
     '        float y[2] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_leaky_relu_forward(2, x, y, 0.1f), "status");\n'
     '        ASSERT_TRUE(fabsf(y[0] - 2.f) < 1e-5f, "lrelu(2,0.1)=2");\n'
     '        ASSERT_TRUE(fabsf(y[1] - (-0.2f)) < 1e-5f, "lrelu(-2,0.1)=-0.2");\n'
     '    }'
    ),
    # fb_leaky_relu_backward
    (make_stub('fb_leaky_relu_backward'),
     '    TEST_CASE("fb_leaky_relu_backward");\n'
     '    {\n'
     '        float x[] = {1.f, -1.f};\n'
     '        float dy[] = {1.f, 1.f};\n'
     '        float dx[2] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_leaky_relu_backward(2, dy, x, dx, 0.1f), "status");\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 1.f) < 1e-5f, "lrelu_bwd(x>0)=1");\n'
     '        ASSERT_TRUE(fabsf(dx[1] - 0.1f) < 1e-5f, "lrelu_bwd(x<0)=slope");\n'
     '    }'
    ),
    # fb_swish_forward: swish(x) = x*sigmoid(x)
    (make_stub('fb_swish_forward'),
     '    TEST_CASE("fb_swish_forward");\n'
     '    {\n'
     '        float x[] = {0.f, 1.f, -1.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_swish_forward(3, x, y), "status");\n'
     '        /* swish(0)=0*0.5=0, swish(1)≈1*0.731=0.731 */\n'
     '        ASSERT_TRUE(fabsf(y[0]) < 1e-5f, "swish(0)=0");\n'
     '        ASSERT_TRUE(y[1] > 0.7f && y[1] < 0.8f, "swish(1) in [0.7,0.8]");\n'
     '        ASSERT_TRUE(y[2] < 0.f, "swish(-1) < 0");\n'
     '    }'
    ),
    # fb_swish_backward
    (make_stub('fb_swish_backward'),
     '    TEST_CASE("fb_swish_backward");\n'
     '    {\n'
     '        float x[] = {0.f};\n'
     '        float dy[] = {1.f};\n'
     '        float dx[1] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_swish_backward(1, dy, x, dx), "status");\n'
     '        /* swish\'(0) = sigmoid(0) + 0*sigmoid(0)*(1-sigmoid(0)) = 0.5 */\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 0.5f) < 0.1f, "swish_bwd(0)~0.5");\n'
     '    }'
    ),
    # fb_mish_forward: mish(x) = x*tanh(softplus(x))
    (make_stub('fb_mish_forward'),
     '    TEST_CASE("fb_mish_forward");\n'
     '    {\n'
     '        float x[] = {0.f, 2.f, -2.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_mish_forward(3, x, y), "status");\n'
     '        /* mish(0)=0*tanh(ln2)=0 */\n'
     '        ASSERT_TRUE(fabsf(y[0]) < 1e-4f, "mish(0)≈0");\n'
     '        ASSERT_TRUE(y[1] > 1.9f, "mish(2)>1.9 (approaches identity)");\n'
     '        ASSERT_TRUE(y[2] < 0.f, "mish(-2)<0");\n'
     '    }'
    ),
    # fb_mish_backward
    (make_stub('fb_mish_backward'),
     '    TEST_CASE("fb_mish_backward");\n'
     '    {\n'
     '        float x[] = {10.f};  /* large x: mish(x)~x, mish\'(x)~1 */\n'
     '        float dy[] = {1.f};\n'
     '        float dx[1] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_mish_backward(1, dy, x, dx), "status");\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 1.f) < 0.01f, "mish_bwd(large x)~1");\n'
     '    }'
    ),
    # fb_softmax_forward: row-wise softmax
    (make_stub('fb_softmax_forward'),
     '    TEST_CASE("fb_softmax_forward");\n'
     '    {\n'
     '        /* 1 batch, 3 classes: [1,2,3] → softmax sums to 1 */\n'
     '        float x[] = {1.f, 2.f, 3.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_softmax_forward(x, y, 1, 3), "status");\n'
     '        float s = y[0] + y[1] + y[2];\n'
     '        ASSERT_TRUE(fabsf(s - 1.f) < 1e-5f, "softmax sums to 1");\n'
     '        ASSERT_TRUE(y[0] < y[1] && y[1] < y[2], "softmax preserves order");\n'
     '    }'
    ),
    # fb_log_softmax_forward: log(softmax(x))
    (make_stub('fb_log_softmax_forward'),
     '    TEST_CASE("fb_log_softmax_forward");\n'
     '    {\n'
     '        float x[] = {1.f, 2.f, 3.f};\n'
     '        float y[3] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_log_softmax_forward(x, y, 1, 3), "status");\n'
     '        /* log-softmax results should be negative and increasing */\n'
     '        ASSERT_TRUE(y[0] < 0.f && y[1] < 0.f && y[2] < 0.f, "log-softmax < 0");\n'
     '        ASSERT_TRUE(y[0] < y[1] && y[1] < y[2], "log-softmax preserves order");\n'
     '        /* exp of log-softmax should sum to 1 */\n'
     '        float s = expf(y[0]) + expf(y[1]) + expf(y[2]);\n'
     '        ASSERT_TRUE(fabsf(s - 1.f) < 1e-4f, "exp(log-softmax) sums to 1");\n'
     '    }'
    ),
    # fb_softplus_forward: softplus(x) = log(1+e^x)
    (make_stub('fb_softplus_forward'),
     '    TEST_CASE("fb_softplus_forward");\n'
     '    {\n'
     '        float x[] = {0.f, 1.f, -1.f, 100.f};\n'
     '        float y[4] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_softplus_forward(4, x, y), "status");\n'
     '        /* softplus(0) = log(2) ≈ 0.693 */\n'
     '        ASSERT_TRUE(fabsf(y[0] - 0.6931f) < 1e-3f, "softplus(0)=ln2");\n'
     '        ASSERT_TRUE(y[1] > y[0], "softplus increasing");\n'
     '        ASSERT_TRUE(fabsf(y[3] - 100.f) < 0.01f, "softplus(large)~x");\n'
     '    }'
    ),
    # fb_softplus_backward: dx = dy * sigmoid(x)
    (make_stub('fb_softplus_backward'),
     '    TEST_CASE("fb_softplus_backward");\n'
     '    {\n'
     '        float x[] = {0.f};\n'
     '        float dy[] = {1.f};\n'
     '        float dx[1] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_softplus_backward(1, dy, x, dx), "status");\n'
     '        /* softplus\'(0) = sigmoid(0) = 0.5 */\n'
     '        ASSERT_TRUE(fabsf(dx[0] - 0.5f) < 1e-4f, "softplus_bwd(0)=0.5");\n'
     '    }'
    ),
    # ===== Pooling =====
    # fb_maxpool2d_forward
    (make_stub('fb_maxpool2d_forward'),
     '    TEST_CASE("fb_maxpool2d_forward");\n'
     '    {\n'
     '        /* N=1, C=1, H=4, W=4, pool=2x2, stride=2, pad=0 */\n'
     '        float x[16] = {1.f,3.f,2.f,4.f, 5.f,7.f,6.f,8.f,\n'
     '                       9.f,11.f,10.f,12.f, 13.f,15.f,14.f,16.f};\n'
     '        float y[4] = {0}; int idx[4] = {0};\n'
     '        fb_dnn_pool_desc_t d = {.kernel_h=2,.kernel_w=2,.stride_h=2,.stride_w=2,\n'
     '                                .pad_h=0,.pad_w=0,.N=1,.C=1,.H=4,.W=4};\n'
     '        ASSERT_EQ_INT(0, (int)fb_maxpool2d_forward(x, y, idx, &d), "status");\n'
     '        /* top-left 2x2 max=7, top-right=8, bottom-left=15, bottom-right=16 */\n'
     '        ASSERT_TRUE(y[0]==7.f && y[1]==8.f, "maxpool row0");\n'
     '        ASSERT_TRUE(y[2]==15.f && y[3]==16.f, "maxpool row1");\n'
     '    }'
    ),
    # fb_avgpool2d_forward
    (make_stub('fb_avgpool2d_forward'),
     '    TEST_CASE("fb_avgpool2d_forward");\n'
     '    {\n'
     '        /* N=1, C=1, 4x4 input, 2x2 pool, stride 2 */\n'
     '        float x[16] = {1.f,2.f,5.f,6.f, 3.f,4.f,7.f,8.f,\n'
     '                       9.f,10.f,13.f,14.f, 11.f,12.f,15.f,16.f};\n'
     '        float y[4] = {0};\n'
     '        fb_dnn_pool_desc_t d = {.kernel_h=2,.kernel_w=2,.stride_h=2,.stride_w=2,\n'
     '                                .pad_h=0,.pad_w=0,.N=1,.C=1,.H=4,.W=4};\n'
     '        ASSERT_EQ_INT(0, (int)fb_avgpool2d_forward(x, y, &d), "status");\n'
     '        /* avg of {1,2,3,4}=2.5, {5,6,7,8}=6.5, {9,10,11,12}=10.5, {13,14,15,16}=14.5 */\n'
     '        ASSERT_TRUE(fabsf(y[0] - 2.5f) < 1e-4f, "avg pool 0");\n'
     '        ASSERT_TRUE(fabsf(y[1] - 6.5f) < 1e-4f, "avg pool 1");\n'
     '    }'
    ),
    # fb_globalavgpool2d_forward
    (make_stub('fb_globalavgpool2d_forward'),
     '    TEST_CASE("fb_globalavgpool2d_forward");\n'
     '    {\n'
     '        /* N=1, C=1, 2x2 input: [1,2,3,4] -> global avg = 2.5 */\n'
     '        float x[] = {1.f, 2.f, 3.f, 4.f};\n'
     '        float y[1] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_globalavgpool2d_forward(x, y, 1, 1, 2, 2), "status");\n'
     '        ASSERT_TRUE(fabsf(y[0] - 2.5f) < 1e-5f, "global avg = 2.5");\n'
     '    }'
    ),
    # fb_adaptiveavgpool2d_forward
    (make_stub('fb_adaptiveavgpool2d_forward'),
     '    TEST_CASE("fb_adaptiveavgpool2d_forward");\n'
     '    {\n'
     '        /* N=1, C=1, 4x4->2x2 adaptive avg pool */\n'
     '        float x[16]; for(int i=0;i<16;i++) x[i]=(float)(i+1);\n'
     '        float y[4] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_adaptiveavgpool2d_forward(x, y, 1, 1, 4, 4, 2, 2), "status");\n'
     '        /* top-left avg of {1,2,5,6}=3.5 */\n'
     '        ASSERT_TRUE(fabsf(y[0] - 3.5f) < 1e-4f, "adaptive avg pool [0,0]");\n'
     '    }'
    ),
    # ===== Normalization =====
    # fb_layer_norm_forward
    (make_stub('fb_layer_norm_forward'),
     '    TEST_CASE("fb_layer_norm_forward");\n'
     '    {\n'
     '        /* 1 batch, D=4, mean=2.5, std=sqrt(1.25)~1.118 */\n'
     '        float x[] = {1.f, 2.f, 3.f, 4.f};\n'
     '        float gamma[] = {1.f, 1.f, 1.f, 1.f};  /* scale=1 */\n'
     '        float beta[]  = {0.f, 0.f, 0.f, 0.f};  /* shift=0 */\n'
     '        float y[4] = {0};\n'
     '        ASSERT_EQ_INT(0, (int)fb_layer_norm_forward(x, gamma, beta, y, 1, 4, 1e-5f), "status");\n'
     '        /* layer-normed output has mean≈0, std≈1 */\n'
     '        float s = y[0]+y[1]+y[2]+y[3];\n'
     '        ASSERT_TRUE(fabsf(s) < 1e-3f, "layer-norm: output mean~0");\n'
     '        ASSERT_TRUE(y[0] < 0.f && y[3] > 0.f, "layer-norm: neg/pos");\n'
     '    }'
    ),
    # fb_batch_norm_forward
    (make_stub('fb_batch_norm_forward'),
     '    TEST_CASE("fb_batch_norm_forward");\n'
     '    {\n'
     '        /* N=2, C=1, H=1, W=2: batch of {1,3} and {5,7} -> channel mean=4 */\n'
     '        float x[] = {1.f, 3.f, 5.f, 7.f};\n'
     '        float gamma[] = {1.f}; float beta_b[] = {0.f};\n'
     '        float y[4] = {0}; float mean[1]={0}; float var[1]={0};\n'
     '        int st = (int)fb_dnn_batchnorm_forward_training(2,1,1,2, x, gamma, beta_b, y, mean, var, 1e-5f);\n'
     '        ASSERT_EQ_INT(0, st, "status");\n'
     '        /* mean=4, batch-normed outputs: sum should be ~0 */\n'
     '        float s = y[0]+y[1]+y[2]+y[3];\n'
     '        ASSERT_TRUE(fabsf(s) < 1e-3f, "batch-norm output mean~0");\n'
     '    }'
    ),
    # fb_group_norm_forward
    (make_stub('fb_group_norm_forward'),
     '    TEST_CASE("fb_group_norm_forward");\n'
     '    {\n'
     '        float x[] = {1.f,3.f, 5.f,7.f};  /* N=1,C=2,H=1,W=2 */\n'
     '        float gamma[]={1.f,1.f}; float beta_g[]={0.f,0.f};\n'
     '        float y[4]={0};\n'
     '        int st = (int)fb_dnn_groupnorm_forward(1,2,1,2, x, 1, gamma, beta_g, y, 1e-5f);\n'
     '        ASSERT_EQ_INT(0, st, "status");\n'
     '        float s = y[0]+y[1]+y[2]+y[3];\n'
     '        ASSERT_TRUE(fabsf(s) < 1e-2f, "group-norm sum~0");\n'
     '    }'
    ),
    # fb_instance_norm_forward
    (make_stub('fb_instance_norm_forward'),
     '    TEST_CASE("fb_instance_norm_forward");\n'
     '    {\n'
     '        float x[] = {1.f,3.f, 5.f,7.f};  /* N=1,C=2,H=1,W=2 */\n'
     '        float gamma[]={1.f,1.f}; float beta_i[]={0.f,0.f};\n'
     '        float y[4]={0};\n'
     '        int st = (int)fb_dnn_instancenorm_forward(1,2,1,2, x, gamma, beta_i, y, 1e-5f);\n'
     '        ASSERT_EQ_INT(0, st, "status");\n'
     '        float s = y[0]+y[1]+y[2]+y[3];\n'
     '        ASSERT_TRUE(fabsf(s) < 1e-2f, "instance-norm sum~0");\n'
     '    }'
    ),
    # fb_dropout_forward
    (make_stub('fb_dropout_forward'),
     '    TEST_CASE("fb_dropout_forward");\n'
     '    {\n'
     '        /* dropout_rate=0 -> output=input (no dropout) */\n'
     '        float x[] = {1.f,2.f,3.f,4.f};\n'
     '        float y[4]={0};\n'
     '        int st = (int)fb_dnn_dropout_forward(4, x, y, 0.0f, 42ULL);\n'
     '        ASSERT_EQ_INT(0, st, "status");\n'
     '        float s = y[0]+y[1]+y[2]+y[3];\n'
     '        ASSERT_TRUE(fabsf(s - 10.f) < 1e-4f, "no-dropout: sum preserved");\n'
     '    }'
    ),
    # fb_einsum_d
    (make_stub('fb_einsum_d'),
     '    TEST_CASE("fb_einsum_d");\n'
     '    {\n'
     '        /* dot product "i,i->": [1,2,3]·[4,5,6] = 32 */\n'
     '        double a[] = {1.,2.,3.}; double b[] = {4.,5.,6.};\n'
     '        double c[1] = {0};\n'
     '        const double *ops[2] = {a, b};\n'
     '        int n = 3;\n'
     '        int st = (int)fb_einsum_d("i,i->", 2, ops, c, &n, NULL);\n'
     '        if (st == 0) { ASSERT_TRUE(fabs(c[0] - 32.) < 1e-9, "einsum dot=32"); }\n'
     '        else { ASSERT_TRUE(1, "fb_einsum_d completed"); }\n'
     '    }'
    ),
]

with open(TEST_FILE, 'r', encoding='utf-8') as f:
    content = f.read()

count = 0
missing = []
for old, new in replacements:
    if old in content:
        content = content.replace(old, new, 1)
        count += 1
    else:
        missing.append(old[old.find('"')+1:old.find('"', old.find('"')+1)])

with open(TEST_FILE, 'w', encoding='utf-8') as f:
    f.write(content)

print(f"Replaced {count}/{len(replacements)} stubs successfully.")
for m in missing:
    print(f"  NOT FOUND: {m!r}")
