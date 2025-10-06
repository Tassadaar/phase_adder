import sys
import gffutils

def phase_adder(filepath: str):
    print(filepath)

if __name__ == '__main__':
    if len(sys.argv) > 1:
        phase_adder(sys.argv[1])
    else:
        exit("Provide a gff3 file name!\nExiting...")
