with open('CMakeLists.txt', 'r', encoding='utf-8') as f:
    content = f.read()
idx = content.find('getrf\\.c')
if idx >= 0:
    print('FOUND getrf\\.c at', idx, ':', repr(content[idx:idx+20]))
else:
    # Try with diff escaping
    idx2 = content.find('getrf' + chr(92) + chr(92) + '.c')
    print('double-backslash search:', idx2)
    idx3 = content.find('getrf' + chr(92) + '.c')
    print('single-backslash search:', idx3)
