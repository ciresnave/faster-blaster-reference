#!/usr/bin/env python3
"""
Generate real test content to replace the parallel-primitives force-fail stubs
in test_judge_missing.c.

Usage: python gen_parallel_tests.py
"""

import re

SRC = r'C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\tests\test_judge_missing.c'

# Each tuple: (op_name, replacement_body)
# The script generates the full TEST_CASE block from name + body.

REPLACEMENTS = [
    # reduce ----------------------------------------------------------------
    ("fb_reduce_sum_s",
     'float x[]={1.f,2.f,3.f,4.f,5.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_sum_s(5,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-15.f)<1e-5f,"sum==15");'),
    ("fb_reduce_sum_d",
     'double x[]={1.,2.,3.,4.,5.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_sum_d(5,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-15.)<1e-10,"sum==15");'),
    ("fb_reduce_sum_i32",
     'int32_t x[]={1,2,3,4,5}; int64_t r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_sum_i32(5,x,&r),"status");\n'
     '        ASSERT_TRUE(r==15,"sum==15");'),
    ("fb_reduce_sum_u32",
     'uint32_t x[]={1,2,3,4,5}; uint64_t r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_sum_u32(5,x,&r),"status");\n'
     '        ASSERT_TRUE(r==15,"sum==15");'),
    ("fb_reduce_prod_s",
     'float x[]={1.f,2.f,3.f,4.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_prod_s(4,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-24.f)<1e-5f,"prod==24");'),
    ("fb_reduce_prod_d",
     'double x[]={1.,2.,3.,4.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_prod_d(4,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-24.)<1e-10,"prod==24");'),
    ("fb_reduce_min_s",
     'float x[]={3.f,1.f,4.f,1.f,5.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_min_s(5,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-1.f)<1e-5f,"min==1");'),
    ("fb_reduce_min_d",
     'double x[]={3.,1.,4.,1.,5.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_min_d(5,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-1.)<1e-10,"min==1");'),
    ("fb_reduce_min_i32",
     'int32_t x[]={3,1,4,1,5}; int32_t r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_min_i32(5,x,&r),"status");\n'
     '        ASSERT_TRUE(r==1,"min==1");'),
    ("fb_reduce_max_s",
     'float x[]={3.f,1.f,4.f,1.f,9.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_max_s(5,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-9.f)<1e-5f,"max==9");'),
    ("fb_reduce_max_d",
     'double x[]={3.,1.,4.,1.,9.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_max_d(5,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-9.)<1e-10,"max==9");'),
    ("fb_reduce_max_i32",
     'int32_t x[]={3,1,4,1,9}; int32_t r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_max_i32(5,x,&r),"status");\n'
     '        ASSERT_TRUE(r==9,"max==9");'),
    ("fb_reduce_argmin_s",
     'float x[]={3.f,1.f,4.f,1.f,5.f}; int idx=-1;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_argmin_s(5,x,&idx),"status");\n'
     '        ASSERT_TRUE(idx==1||idx==3,"argmin==1 or 3");'),
    ("fb_reduce_argmin_d",
     'double x[]={3.,1.,4.,1.,5.}; int idx=-1;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_argmin_d(5,x,&idx),"status");\n'
     '        ASSERT_TRUE(idx==1||idx==3,"argmin==1 or 3");'),
    ("fb_reduce_argmax_s",
     'float x[]={3.f,1.f,4.f,1.f,9.f}; int idx=-1;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_argmax_s(5,x,&idx),"status");\n'
     '        ASSERT_TRUE(idx==4,"argmax==4");'),
    ("fb_reduce_argmax_d",
     'double x[]={3.,1.,4.,1.,9.}; int idx=-1;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_argmax_d(5,x,&idx),"status");\n'
     '        ASSERT_TRUE(idx==4,"argmax==4");'),
    ("fb_reduce_norm1_s",
     'float x[]={-1.f,2.f,-3.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_norm1_s(3,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-6.f)<1e-5f,"norm1==6");'),
    ("fb_reduce_norm1_d",
     'double x[]={-1.,2.,-3.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_norm1_d(3,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-6.)<1e-10,"norm1==6");'),
    ("fb_reduce_norm2_s",
     'float x[]={3.f,4.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_norm2_s(2,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-5.f)<1e-5f,"norm2==5");'),
    ("fb_reduce_norm2_d",
     'double x[]={3.,4.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_norm2_d(2,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-5.)<1e-10,"norm2==5");'),
    ("fb_reduce_norminf_s",
     'float x[]={-5.f,3.f,-2.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_norminf_s(3,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-5.f)<1e-5f,"norminf==5");'),
    ("fb_reduce_norminf_d",
     'double x[]={-5.,3.,-2.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_norminf_d(3,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-5.)<1e-10,"norminf==5");'),
    ("fb_reduce_var_s",
     '/* variance([2,4,4,4,5,5,7,9])=4 */\n'
     '        float x[]={2.f,4.f,4.f,4.f,5.f,5.f,7.f,9.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_var_s(8,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-4.f)<0.02f,"var~4");'),
    ("fb_reduce_var_d",
     'double x[]={2.,4.,4.,4.,5.,5.,7.,9.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_var_d(8,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-4.)<1e-6,"var==4");'),
    ("fb_reduce_std_s",
     '/* std([2,4,4,4,5,5,7,9])=2 */\n'
     '        float x[]={2.f,4.f,4.f,4.f,5.f,5.f,7.f,9.f}; float r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_std_s(8,x,&r),"status");\n'
     '        ASSERT_TRUE(fabsf(r-2.f)<0.01f,"std~2");'),
    ("fb_reduce_std_d",
     'double x[]={2.,4.,4.,4.,5.,5.,7.,9.}; double r=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_std_d(8,x,&r),"status");\n'
     '        ASSERT_TRUE(fabs(r-2.)<1e-6,"std==2");'),
    # Axis reductions
    ("fb_reduce_axis_sum_s",
     '/* 2x3 matrix [[1,2,3],[4,5,6]], axis=0 => [5,7,9] */\n'
     '        float A[]={1.f,2.f,3.f,4.f,5.f,6.f}; float out[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_axis_sum_s(2,3,A,0,out),"status");\n'
     '        ASSERT_TRUE(fabsf(out[0]-5.f)<1e-5f,"col0_sum==5");\n'
     '        ASSERT_TRUE(fabsf(out[2]-9.f)<1e-5f,"col2_sum==9");'),
    ("fb_reduce_axis_sum_d",
     'double A[]={1.,2.,3.,4.,5.,6.}; double out[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_axis_sum_d(2,3,A,0,out),"status");\n'
     '        ASSERT_TRUE(fabs(out[0]-5.)<1e-10,"col0_sum==5");'),
    ("fb_reduce_axis_max_s",
     'float A[]={1.f,5.f,3.f,4.f,2.f,6.f}; float out[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_axis_max_s(2,3,A,0,out),"status");\n'
     '        ASSERT_TRUE(fabsf(out[0]-4.f)<1e-5f,"col0_max==4");'),
    ("fb_reduce_axis_max_d",
     'double A[]={1.,5.,3.,4.,2.,6.}; double out[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_axis_max_d(2,3,A,0,out),"status");\n'
     '        ASSERT_TRUE(fabs(out[0]-4.)<1e-10,"col0_max==4");'),
    ("fb_reduce_axis_min_s",
     'float A[]={1.f,5.f,3.f,4.f,2.f,6.f}; float out[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_reduce_axis_min_s(2,3,A,0,out),"status");\n'
     '        ASSERT_TRUE(fabsf(out[0]-1.f)<1e-5f,"col0_min==1");'),
    # scans -----------------------------------------------------------------
    ("fb_scan_sum_s",
     'float x[]={1.f,2.f,3.f,4.f}; float y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_sum_s(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabsf(y[3]-10.f)<1e-5f,"inclusive_last==10");'),
    ("fb_scan_sum_d",
     'double x[]={1.,2.,3.,4.}; double y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_sum_d(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabs(y[3]-10.)<1e-10,"inclusive_last==10");'),
    ("fb_scan_sum_i32",
     'int32_t x[]={1,2,3,4}; int64_t y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_sum_i32(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(y[3]==10,"inclusive_last==10");'),
    ("fb_scan_sum_u32",
     'uint32_t x[]={1,2,3,4}; uint64_t y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_sum_u32(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(y[3]==10,"inclusive_last==10");'),
    ("fb_scan_min_s",
     'float x[]={4.f,3.f,1.f,2.f}; float y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_min_s(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabsf(y[3]-1.f)<1e-5f,"running_min_last==1");'),
    ("fb_scan_min_d",
     'double x[]={4.,3.,1.,2.}; double y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_min_d(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabs(y[3]-1.)<1e-10,"running_min_last==1");'),
    ("fb_scan_max_s",
     'float x[]={1.f,3.f,2.f,4.f}; float y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_max_s(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabsf(y[3]-4.f)<1e-5f,"running_max_last==4");'),
    ("fb_scan_max_d",
     'double x[]={1.,3.,2.,4.}; double y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_max_d(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabs(y[3]-4.)<1e-10,"running_max_last==4");'),
    ("fb_scan_prod_s",
     'float x[]={1.f,2.f,3.f,4.f}; float y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_prod_s(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabsf(y[3]-24.f)<1e-5f,"running_prod_last==24");'),
    ("fb_scan_prod_d",
     'double x[]={1.,2.,3.,4.}; double y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_prod_d(4,x,y,1),"status");\n'
     '        ASSERT_TRUE(fabs(y[3]-24.)<1e-10,"running_prod_last==24");'),
    ("fb_scan_segmented_sum_s",
     '/* segments: [1,2] [3,4] => [1,3] [3,7] */\n'
     '        float x[]={1.f,2.f,3.f,4.f}; int flags[]={1,0,1,0}; float y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_segmented_sum_s(4,x,flags,y,1),"status");\n'
     '        ASSERT_TRUE(fabsf(y[1]-3.f)<1e-5f,"seg0_last==3");\n'
     '        ASSERT_TRUE(fabsf(y[3]-7.f)<1e-5f,"seg1_last==7");'),
    ("fb_scan_segmented_sum_d",
     'double x[]={1.,2.,3.,4.}; int flags[]={1,0,1,0}; double y[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scan_segmented_sum_d(4,x,flags,y,1),"status");\n'
     '        ASSERT_TRUE(fabs(y[1]-3.)<1e-10,"seg0_last==3");'),
    # gather / scatter -------------------------------------------------------
    ("fb_gather_s",
     'float src[]={10.f,20.f,30.f,40.f}; int idx[]={3,1,0}; float dst[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_gather_s(3,src,idx,dst),"status");\n'
     '        ASSERT_TRUE(fabsf(dst[0]-40.f)<1e-5f,"dst[0]==40");\n'
     '        ASSERT_TRUE(fabsf(dst[1]-20.f)<1e-5f,"dst[1]==20");'),
    ("fb_gather_d",
     'double src[]={10.,20.,30.,40.}; int idx[]={3,1,0}; double dst[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_gather_d(3,src,idx,dst),"status");\n'
     '        ASSERT_TRUE(fabs(dst[0]-40.)<1e-10,"dst[0]==40");'),
    ("fb_gather_i32",
     'int32_t src[]={10,20,30,40}; int idx[]={3,1,0}; int32_t dst[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_gather_i32(3,src,idx,dst),"status");\n'
     '        ASSERT_TRUE(dst[0]==40,"dst[0]==40");'),
    ("fb_scatter_s",
     '/* scatter [10,20,30] at [0,2,4] into 5-element dst */\n'
     '        float src[]={10.f,20.f,30.f}; int idx[]={0,2,4}; float dst[5]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scatter_s(3,src,idx,dst,5),"status");\n'
     '        ASSERT_TRUE(fabsf(dst[0]-10.f)<1e-5f,"dst[0]==10");\n'
     '        ASSERT_TRUE(fabsf(dst[4]-30.f)<1e-5f,"dst[4]==30");'),
    ("fb_scatter_d",
     'double src[]={10.,20.,30.}; int idx[]={0,2,4}; double dst[5]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scatter_d(3,src,idx,dst,5),"status");\n'
     '        ASSERT_TRUE(fabs(dst[4]-30.)<1e-10,"dst[4]==30");'),
    ("fb_scatter_i32",
     'int32_t src[]={10,20,30}; int idx[]={0,2,4}; int32_t dst[5]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scatter_i32(3,src,idx,dst,5),"status");\n'
     '        ASSERT_TRUE(dst[0]==10,"dst[0]==10");'),
    ("fb_scatter_add_s",
     '/* scatter_add: dst[0]+=10+30, dst[2]+=20 */\n'
     '        float src[]={10.f,20.f,30.f}; int idx[]={0,2,0}; float dst[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scatter_add_s(3,src,idx,dst,3),"status");\n'
     '        ASSERT_TRUE(fabsf(dst[0]-40.f)<1e-5f,"dst[0]==40");'),
    ("fb_scatter_add_d",
     'double src[]={10.,20.,30.}; int idx[]={0,2,0}; double dst[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_scatter_add_d(3,src,idx,dst,3),"status");\n'
     '        ASSERT_TRUE(fabs(dst[0]-40.)<1e-10,"dst[0]==40");'),
    # compress ---------------------------------------------------------------
    ("fb_compress_s",
     '/* compress [10,20,30,40] with mask [1,0,1,0] => [10,30] */\n'
     '        float src[]={10.f,20.f,30.f,40.f}; int mask[]={1,0,1,0};\n'
     '        float out[4]={0}; int out_n=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_compress_s(4,src,mask,out,&out_n),"status");\n'
     '        ASSERT_TRUE(out_n==2,"out_n==2");\n'
     '        ASSERT_TRUE(fabsf(out[0]-10.f)<1e-5f,"out[0]==10");'),
    ("fb_compress_d",
     'double src[]={10.,20.,30.,40.}; int mask[]={1,0,1,0};\n'
     '        double out[4]={0}; int out_n=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_compress_d(4,src,mask,out,&out_n),"status");\n'
     '        ASSERT_TRUE(out_n==2,"out_n==2");'),
    # transform --------------------------------------------------------------
    ("fb_transform_s",
     'float x[]={1.f,4.f,9.f}; float y[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_transform_s(3,x,y,sqrtf),"status");\n'
     '        ASSERT_TRUE(fabsf(y[0]-1.f)<1e-5f,"y[0]==1");\n'
     '        ASSERT_TRUE(fabsf(y[2]-3.f)<1e-5f,"y[2]==3");'),
    ("fb_transform_d",
     'double x[]={1.,4.,9.}; double y[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_transform_d(3,x,y,sqrt),"status");\n'
     '        ASSERT_TRUE(fabs(y[2]-3.)<1e-10,"y[2]==3");'),
    ("fb_transform2_s",
     'float x[]={1.f,2.f,3.f}, z[]={4.f,5.f,6.f}; float y[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_transform2_s(3,x,z,y,_tadd_s),"status");\n'
     '        ASSERT_TRUE(fabsf(y[0]-5.f)<1e-5f,"y[0]==5");'),
    ("fb_transform2_d",
     'double x[]={1.,2.,3.}, z[]={4.,5.,6.}; double y[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_transform2_d(3,x,z,y,_tadd_d),"status");\n'
     '        ASSERT_TRUE(fabs(y[0]-5.)<1e-10,"y[0]==5");'),
    # clamp ------------------------------------------------------------------
    ("fb_clamp_s",
     'float x[]={-1.f,0.5f,2.f}; float y[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_clamp_s(3,x,0.f,1.f,y),"status");\n'
     '        ASSERT_TRUE(fabsf(y[0]-0.f)<1e-5f,"y[0]==0");\n'
     '        ASSERT_TRUE(fabsf(y[1]-0.5f)<1e-5f,"y[1]==0.5");\n'
     '        ASSERT_TRUE(fabsf(y[2]-1.f)<1e-5f,"y[2]==1");'),
    ("fb_clamp_d",
     'double x[]={-1.,0.5,2.}; double y[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_clamp_d(3,x,0.,1.,y),"status");\n'
     '        ASSERT_TRUE(fabs(y[2]-1.)<1e-10,"y[2]==1");'),
    # histogram --------------------------------------------------------------
    ("fb_histogram_u32",
     'uint32_t x[]={0,1,1,2,3,3,3}; uint64_t bins[4]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_histogram_u32(7,x,4,bins),"status");\n'
     '        ASSERT_TRUE(bins[0]==1,"bin[0]==1");\n'
     '        ASSERT_TRUE(bins[3]==3,"bin[3]==3");'),
    ("fb_histogram_s",
     'float x[]={0.1f,0.5f,0.9f,1.5f}; uint64_t bins[2]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_histogram_s(4,x,0.f,2.f,2,bins),"status");\n'
     '        ASSERT_TRUE(bins[0]==3,"bin[0]==3");\n'
     '        ASSERT_TRUE(bins[1]==1,"bin[1]==1");'),
    ("fb_histogram_d",
     'double x[]={0.1,0.5,0.9,1.5}; uint64_t bins[2]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_histogram_d(4,x,0.,2.,2,bins),"status");\n'
     '        ASSERT_TRUE(bins[0]==3,"bin[0]==3");'),
    # sort -------------------------------------------------------------------
    ("fb_sort_u32",
     'uint32_t keys[]={3,1,4,1,5,9,2,6};\n'
     '        ASSERT_EQ_INT(0,(int)fb_sort_u32(8,keys),"status");\n'
     '        ASSERT_TRUE(keys[0]==1,"keys[0]==1");\n'
     '        ASSERT_TRUE(keys[7]==9,"keys[7]==9");'),
    ("fb_sort_u64",
     'uint64_t keys[]={3,1,4,1,5,9,2,6};\n'
     '        ASSERT_EQ_INT(0,(int)fb_sort_u64(8,keys),"status");\n'
     '        ASSERT_TRUE(keys[0]==1,"keys[0]==1");\n'
     '        ASSERT_TRUE(keys[7]==9,"keys[7]==9");'),
    ("fb_sort_by_key_s",
     'float keys[]={3.f,1.f,2.f}; float vals[]={30.f,10.f,20.f};\n'
     '        ASSERT_EQ_INT(0,(int)fb_sort_by_key_s(3,keys,vals),"status");\n'
     '        ASSERT_TRUE(fabsf(keys[0]-1.f)<1e-5f,"keys[0]==1");\n'
     '        ASSERT_TRUE(fabsf(vals[0]-10.f)<1e-5f,"vals[0]==10");'),
    ("fb_sort_by_key_d",
     'double keys[]={3.,1.,2.}; double vals[]={30.,10.,20.};\n'
     '        ASSERT_EQ_INT(0,(int)fb_sort_by_key_d(3,keys,vals),"status");\n'
     '        ASSERT_TRUE(fabs(keys[0]-1.)<1e-10,"keys[0]==1");'),
    ("fb_sort_by_key_u32",
     'uint32_t keys[]={3,1,2}; uint32_t vals[]={30,10,20};\n'
     '        ASSERT_EQ_INT(0,(int)fb_sort_by_key_u32(3,keys,vals),"status");\n'
     '        ASSERT_TRUE(keys[0]==1,"keys[0]==1");\n'
     '        ASSERT_TRUE(vals[0]==10,"vals[0]==10");'),
    ("fb_sort_by_key_i32",
     'int32_t keys[]={3,1,2}; int32_t vals[]={30,10,20};\n'
     '        ASSERT_EQ_INT(0,(int)fb_sort_by_key_i32(3,keys,vals),"status");\n'
     '        ASSERT_TRUE(keys[0]==1,"keys[0]==1");'),
    ("fb_argsort_s",
     'float x[]={3.f,1.f,4.f,1.f,5.f}; int idx[5]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_argsort_s(5,x,idx),"status");\n'
     '        ASSERT_TRUE(x[idx[0]]<=x[idx[1]],"sorted ascending");'),
    ("fb_argsort_d",
     'double x[]={3.,1.,4.,1.,5.}; int idx[5]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_argsort_d(5,x,idx),"status");\n'
     '        ASSERT_TRUE(x[idx[0]]<=x[idx[1]],"sorted ascending");'),
    ("fb_topk_s",
     'float x[]={3.f,1.f,4.f,1.f,5.f,9.f}; float kv[3]={0}; int ki[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_topk_s(6,3,x,kv,ki),"status");\n'
     '        ASSERT_TRUE(fabsf(kv[0]-9.f)<1e-5f,"top1==9");'),
    ("fb_topk_d",
     'double x[]={3.,1.,4.,1.,5.,9.}; double kv[3]={0}; int ki[3]={0};\n'
     '        ASSERT_EQ_INT(0,(int)fb_topk_d(6,3,x,kv,ki),"status");\n'
     '        ASSERT_TRUE(fabs(kv[0]-9.)<1e-10,"top1==9");'),
    ("fb_unique_u32",
     'uint32_t in[]={1,2,1,3,2,4}; uint32_t out[6]={0}; int on=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_unique_u32(6,in,out,&on),"status");\n'
     '        ASSERT_TRUE(on==4,"4_unique");'),
    ("fb_unique_i32",
     'int32_t in[]={1,2,1,3,2,4}; int32_t out[6]={0}; int on=0;\n'
     '        ASSERT_EQ_INT(0,(int)fb_unique_i32(6,in,out,&on),"status");\n'
     '        ASSERT_TRUE(on==4,"4_unique");'),
]

def build_replacement(name, body):
    return (
        f'    TEST_CASE("{name} (unimplemented)");\n'
        f'    {{\n'
        f'        int info = -1;\n'
        f'        ASSERT_EQ_INT(0, info, "{name} is unimplemented");\n'
        f'    }}'
    ), (
        f'    /* {name} */\n'
        f'    TEST_CASE("{name}");\n'
        f'    {{\n'
        f'        {body}\n'
        f'    }}'
    )

def main():
    with open(SRC, encoding='utf-8') as f:
        content = f.read()

    # 1. Add headers if not present
    HEADER_INJECT = '#include <fb_parallel.h>\n'
    if HEADER_INJECT not in content:
        content = content.replace('#include <blas_reference.h>\n',
                                  '#include <blas_reference.h>\n' + HEADER_INJECT)
        print("  added fb_parallel.h include")

    # 2. Add helper functions for transform2 before the test function
    HELPERS = (
        '/* Helper functions for fb_transform2 tests */\n'
        'static float _tadd_s(float a, float b) { return a + b; }\n'
        'static double _tadd_d(double a, double b) { return a + b; }\n'
        '\n'
    )
    FUNC_START = 'void test_judge_missing_operations(void) {'
    if '_tadd_s' not in content:
        content = content.replace(FUNC_START, HELPERS + FUNC_START)
        print("  added transform2 helpers")

    # 3. Replace all stubs
    for name, body in REPLACEMENTS:
        old, new = build_replacement(name, body)
        if old not in content:
            print(f"WARNING: stub for {name} not found!")
            continue
        count = content.count(old)
        if count != 1:
            print(f"WARNING: {name} stub appears {count} times")
        content = content.replace(old, new, 1)
        print(f"  replaced {name}")

    with open(SRC, 'w', encoding='utf-8') as f:
        f.write(content)
    print("Done.")

if __name__ == '__main__':
    main()
