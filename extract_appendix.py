import re
import os

list_file = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster/FASTER-BLASTER-OPERATIONS-LIST-APPENDIX.md'

with open(list_file, 'r', encoding='utf-8') as f:
    text = f.read()

# Extract lines from inside the ```text block
matches = re.search(r'```text\n(.*?)\n```', text, re.DOTALL)
if matches:
    ops_appendix = matches.group(1).split('\n')
    ops_appendix = [op.strip() for op in ops_appendix if op.strip()]
    print(f"Loaded {len(ops_appendix)} ops from appendix.")
    
    # Let's save them to a clean text file
    out1 = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/all_operations_expected.txt'
    with open(out1, 'w') as f:
        for op in ops_appendix:
            f.write(op + '\n')
else:
    print("Could not find the text block!")
