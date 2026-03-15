"""
GO Annotation Fetcher
=====================
Usage:
  python main.py              Launch the GUI (default)
  python main.py gui          Launch the GUI explicitly
  python main.py cli [args]   Run in command-line mode

CLI examples:
  python main.py cli --file ids.txt --output-dir ./results
  python main.py cli --ids P04637 Q9Y261 --output-name tp53_run
  python main.py cli --file ids.txt --pdb-enrichment
  python main.py cli --help
"""

import sys


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "cli":
        sys.argv.pop(1)
        from cli import main as cli_main
        cli_main()
    else:
        if len(sys.argv) > 1 and sys.argv[1] == "gui":
            sys.argv.pop(1)
        from gui import main as gui_main
        gui_main()


if __name__ == "__main__":
    main()
