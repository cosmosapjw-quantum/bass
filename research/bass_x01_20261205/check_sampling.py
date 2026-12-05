"""Write native reconstruction-refinement results."""
import argparse
from pathlib import Path

from polyalgorithm import run_native

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).parent / "native" / "rust" / "sampling_results.json")
    run_native("sampling", parser.parse_args().output)
