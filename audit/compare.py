"""Check the built PDF against the submitted file, independently of PDF metadata."""
from pathlib import Path
import re
import subprocess
import sys
import unicodedata


def extracted(file):
    data = subprocess.check_output(["pdftotext", "-layout", "-enc", "UTF-8", str(file), "-"],
                                   timeout=45)
    pages = unicodedata.normalize("NFKC", data.decode("utf8")).split("\f")
    return [re.sub(r"\s+", "", text) for text in pages if text.strip()]


if __name__ == "__main__":
    original, rebuilt = map(extracted, sys.argv[1:])
    if not original or original != rebuilt:
        raise SystemExit("The typeset page text differs. Check the PDF and rebuild.")
    print("Submitted and rebuilt PDF page text agrees after normalizing Unicode and whitespace.",
          len(original), "pages.")
