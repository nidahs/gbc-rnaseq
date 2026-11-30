"""Downstream analysis of nf-core/rnaseq output (differential expression,
PCA, volcano plot, heatmap, GSEA). All settings come from a YAML file.

Usage (from the repository root):
    python run_analysis.py                                # uses analysis/config.yaml
    python run_analysis.py --config my_study.yaml         # your own settings
"""
import argparse                                   # reads options typed after the script name
from pathlib import Path                          # to check that the config file exists

from gbc_analysis.config import AnalysisConfig    # our settings class (step 2)
from gbc_analysis.pipeline import run             # runs the whole analysis (step 7)


def main() -> None:
    # set up the command-line options; description=__doc__ shows the text above with --help
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    # the only option: which config file to use (defaults to ours)
    parser.add_argument("--config", default="analysis/config.yaml",
                        help="YAML settings file (default: analysis/config.yaml)")
    args = parser.parse_args()                    # read what the user typed
    # stop early with a short, clear message if the config file isn't there
    if not Path(args.config).exists():
        parser.error(f"config file not found: {args.config}\n"
                     f"(looked in {Path.cwd()}; run this from the repository root "
                     f"or give the full path)")
    cfg = AnalysisConfig.from_yaml(args.config)   # load and check the settings
    run(cfg)                                      # run everything


# only run main() when this file is run directly (not when it's imported)
if __name__ == "__main__":
    main()