#!/usr/bin/env python3
"""Multi-Target Peptide Screening Pipeline.

Usage:
    python main.py                          # uses config.yaml in current directory
    python main.py --config path/to.yaml    # uses specified config file
"""

import argparse
import sys


def main():
    parser = argparse.ArgumentParser(
        description="Multi-Target Peptide Screening from PDB Data"
    )
    parser.add_argument(
        "--config", "-c",
        default="config.yaml",
        help="Path to configuration YAML file (default: config.yaml)",
    )
    args = parser.parse_args()
    print(f"Config: {args.config}")
    print("Pipeline not yet implemented.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
