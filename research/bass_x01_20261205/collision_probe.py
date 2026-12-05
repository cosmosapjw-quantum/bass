"""Write finite Thomson diagnostics from the native X0.1 executable."""
import argparse
from pathlib import Path

from polyalgorithm import run_native

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    run_native("physics", parser.parse_args().output)
