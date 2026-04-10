import re
with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt', 'r', encoding='utf-8') as f:
    text = f.read()

text = re.sub(r'target_include_directories\(test_missing_extensions PRIVATE .*\)', r'target_include_directories(test_missing_extensions PRIVATE ${CMAKE_SOURCE_DIR}/tests)', text)

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt', 'w', encoding='utf-8') as f:
    f.write(text)
