# CMake generated Testfile for 
# Source directory: C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference
# Build directory: C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build-extended
# 
# This file includes the relevant testing commands required for 
# testing this directory and lists subdirectories to be tested as well.
add_test(test_blas_level1 "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build-extended/test_blas_level1.exe")
set_tests_properties(test_blas_level1 PROPERTIES  LABELS "blas_level1" _BACKTRACE_TRIPLES "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;1671;add_test;C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;0;")
add_test(test_blas_level1_extended "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build-extended/test_blas_level1_extended.exe")
set_tests_properties(test_blas_level1_extended PROPERTIES  LABELS "blas_level1" _BACKTRACE_TRIPLES "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;1673;add_test;C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;0;")
add_test(test_blas_level2 "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build-extended/test_blas_level2.exe")
set_tests_properties(test_blas_level2 PROPERTIES  LABELS "blas_level2" _BACKTRACE_TRIPLES "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;1675;add_test;C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;0;")
add_test(test_blas_level2_extended "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build-extended/test_blas_level2_extended.exe")
set_tests_properties(test_blas_level2_extended PROPERTIES  LABELS "blas_level2" _BACKTRACE_TRIPLES "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;1677;add_test;C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;0;")
add_test(test_blas_level3_extended "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/build-extended/test_blas_level3_extended.exe")
set_tests_properties(test_blas_level3_extended PROPERTIES  LABELS "blas_level3" _BACKTRACE_TRIPLES "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;1679;add_test;C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt;0;")
subdirs("tests")
