"""Rebuild the note in a clean directory. Only the source is read."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shutil
import subprocess
import sys
from reportlab.pdfgen.canvas import Canvas


def header(path):
    c = Canvas(str(path), pagesize=(446.4, 15), invariant=1, pageCompression=1)
    c.setTitle("Running head")
    c.setFillColorRGB(.105, .305, .37)
    c.setFont("Helvetica-Bold", 8)
    c.drawString(0, 7, "STABLE HOMOTOPY")
    c.setFont("Helvetica", 8)
    c.drawRightString(446.4, 7, "OPENAI CODEX     /     DECEMBER 2026")
    c.setStrokeColorRGB(.57, .69, .72)
    c.setLineWidth(.55)
    c.line(0, .5, 446.4, .5)
    c.showPage()
    c.save()


def build(source, output):
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        shutil.copyfile(source, work / "manuscript.tex")
        header(work / "running.pdf")
        env = dict(os.environ, SOURCE_DATE_EPOCH="1797033600", FORCE_SOURCE_DATE="1",
                   openin_any="p", openout_any="p", TZ="UTC")
        cmd = ["pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
               "-halt-on-error", "-file-line-error", "manuscript.tex"]
        if os.name == "nt":
            cmd.insert(1, "--disable-installer")
        for _ in range(3):
            proc = subprocess.run(cmd, cwd=work, env=env, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, timeout=90)
            if proc.returncode:
                print(proc.stdout.decode(errors="replace")[-2400:])
                raise SystemExit("TeX compilation failed")
        log = (work / "manuscript.log").read_text(errors="replace")
        for line in log.splitlines():
            if "Warning:" in line or "full " in line or "Output written" in line:
                print(line)
        if any(x in log for x in ("Overfull", "undefined references", "multiply defined",
                                   "Rerun to get cross-references right", "Missing character:")):
            raise SystemExit("Inspect the typesetting diagnostics.")
        shutil.copyfile(work / "manuscript.pdf", output)


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("manuscript.tex"),
          Path(sys.argv[2]) if len(sys.argv) > 2 else Path("manuscript.pdf"))
