import sys

def main():
    test_file = "C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/tests/test_lapack_drivers.c"
    with open(test_file, "r") as f:
        content = f.read()

    # Replace sggsvd3 with sggsvd
    updated = content.replace("sggsvd3_", "sggsvd_")
    updated = updated.replace("test_sggsvd3", "test_sggsvd")
    
    with open(test_file, "w") as f:
        f.write(updated)
        
    print("Fixed sggsvd")

if __name__ == "__main__":
    main()
