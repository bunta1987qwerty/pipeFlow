#!/usr/bin/env python3
"""Writes the numerical tables and the code listing of the airfoil paper (report_final/appendix_*.tex); then builds the part reports, if present."""
import csv, math, re, subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
rep = root / "report_final"
R = root / "results" / "final"

def esc(t):
    return t.replace("\\", r"\textbackslash{}").replace("_", r"\_").replace("&", r"\&").replace("%", r"\%").replace("#", r"\#")

def rows(path):
    if not path.exists(): return []
    with path.open() as f: return list(csv.DictReader(f))

FIELDS = [("x_over_c", "$x/c$"), ("s_over_c", "$s/c$"), ("ue_over_uinf", "$U_e/U_\\infty$"), ("theta_over_c", "$\\theta/c$"),
          ("delta_star_over_c", "$\\delta^*/c$"), ("delta99_over_c", "$\\delta_{99}/c$"), ("delta3_over_c", "$\\delta_3/c$"),
          ("h12", "$H_{12}$"), ("h32", "$H_{32}$"), ("cf_local", "$c_f$")]

def fmt(v):
    x = float(v)
    return f"{x:.4g}" if math.isfinite(x) else "--"

def sampled(name, step=0.02):
    lam = rows(R / f"{name}.csv"); tur = rows(R / f"{name}.csv.turbulent.csv")
    nose = min(range(len(lam)), key=lambda i: float(lam[i]["x_over_c"])) if lam else 0
    out, next_x = [], 0.0
    for branch, data in (("L", lam[nose:]), ("T", tur)):
        for k, r in enumerate(data):
            x = float(r["x_over_c"])
            event = k == 0 or k == len(data) - 1
            if x >= next_x - 1e-9 or event:
                out.append((branch, r))
                if x >= next_x - 1e-9: next_x = math.floor(x / step + 1e-9) * step + step
    return out

tables = [("NACA 2412 upper surface, $Re=2.2\\times10^6$, $\\alpha=12.4^\\circ$", "naca_upper_cs_2200000"),
          ("NACA 2412 lower surface, $Re=2.2\\times10^6$, $\\alpha=12.4^\\circ$ (tripped at $x/c=0.05$)", "naca_lower_cs_2200000"),
          ("EQH 1260, $Re=3.2\\times10^6$, Cebeci--Smith", "eqh_cs_3200000"),
          ("EQH 1260, $Re=3.2\\times10^6$, Abu-Ghannam \\& Shaw", "eqh_ags_3200000")]
out = [r"Profiles are sampled every $0.02c$ downstream of the leading edge, together with the first and last station of each branch "
       r"(L = laminar, T = turbulent). The full-resolution profiles, at a surface step of $0.0005c$, "
       r"are written by the program of Appendix~\ref{app:code}. A dash marks a quantity that the method does not supply there, such as $H_{12}$ at laminar separation."]
for title, name in tables:
    out += [r"\subsection*{" + title + "}", r"\scriptsize\setlength{\tabcolsep}{3pt}",
            r"\begin{longtable}{c" + "r" * len(FIELDS) + "}", r"\toprule & " + " & ".join(h for _, h in FIELDS) + r"\\\midrule\endhead"]
    for branch, r in sampled(name):
        out.append(branch + " & " + " & ".join(fmt(r[k]) for k, _ in FIELDS) + r"\\")
    out += [r"\bottomrule\end{longtable}\normalsize"]
# Drag table
drag = {}
for line in (R / "drag.txt").read_text().splitlines():
    w = line.split()
    if w[0] == "eqh_resweep":
        val = float([t for t in w if "proxy=" in t or "estimate=" in t][0].split("=")[1])
        drag[(w[1].split("=")[1], int(w[2].split("=")[1]))] = val
res = sorted({re_ for _, re_ in drag})
models = ["cs", "ags0.05", "ags0.1", "ags0.2"]
out += [r"\subsection*{EQH 1260 drag against Reynolds number}", r"\small",
        r"\begin{longtable}{r" + "r" * len(models) + "}",
        r"\toprule $Re\times10^{-6}$ & Cebeci--Smith & A-G\&S $Tu=0.05\%$ & A-G\&S $0.1\%$ & A-G\&S $0.2\%$\\\midrule\endfirsthead\endhead"]
for re_ in res:
    out.append(f"{re_/1e6:.2f} & " + " & ".join(f"{drag[(m, re_)]:.5f}" for m in models) + r"\\")
out += [r"\bottomrule\end{longtable}\normalsize"]
(rep / "appendix_tables.tex").write_text("\n".join(out) + "\n")

# Code appendix: the single-file stage-1 solver in full, then a pointer to the attached archive.
listing_dir = rep / "listings"; listing_dir.mkdir(exist_ok=True)
single = root / "standalone" / "ibl_airfoil.cpp"
(listing_dir / "ibl_airfoil.cpp").write_text(single.read_text().encode("ascii", "backslashreplace").decode("ascii"))

def listing_tex(files, stem):
    """Copy each source file to listings/ (ASCII) and return one lstinputlisting per file, titled with its path."""
    tex = []
    for f in files:
        name = f"{stem}_" + str(f.relative_to(root / "src")).replace("/", "__")
        (listing_dir / name).write_text(f.read_text().encode("ascii", "backslashreplace").decode("ascii"))
        tex.append(r"\lstinputlisting[language=C++,title={\texttt{" + str(f.relative_to(root)).replace("_", r"\_") + "}}]{listings/" + name + "}")
    return tex

def target_sources(target):
    """Source files of a CMake executable."""
    m = re.search(r"add_executable\(" + target + r"\s([^)]*)\)", (root / "CMakeLists.txt").read_text())
    return [root / f for f in m.group(1).split()]

srcs = target_sources("airfoil")
hdrs = {h for d in {p.parent for p in srcs} for h in d.glob("*.hpp")} | {root / "src/numerics/derivative.hpp"}
modular = sorted(set(srcs) | hdrs, key=lambda p: (p.parent != root / "src/app", str(p)))
n_mod = sum(len(p.read_text().splitlines()) for p in modular)
mod_tex = listing_tex(modular, "airfoil")
ext = []
for t in ("pipe_integral", "pipe_march", "pipe_rect", "pipe_thermal", "airfoil_drag", "wake_drag"):
    for f in target_sources(t):
        ext += [x for x in (f.with_suffix(".hpp"), f) if x.exists() and x not in ext and x not in modular]
n_ext = sum(len(p.read_text().splitlines()) for p in ext)
(rep / "appendix_code_ext.tex").write_text("\n".join(
    [r"\section{Solver code for Parts 2--4}\label{app:codeext}",
     r"The C++ programs added for Parts 2--4 (" + str(n_ext) + r" lines): the drag tools of Part 2, the pipe and duct marchers of Part 3 and the "
     r"heated-tube solver of Part 4. The command-line helpers they share (\texttt{src/app/cli.hpp}) are listed with Part 1's code. The Python "
     r"scripts that run the cases, make the figures and check the results are in \texttt{pipeFlow\_code.zip}."] + listing_tex(ext, "ext")) + "\n")
code = [
    r"The program below is complete in one file. It contains the course methods (Thwaites, Cebeci--Smith and Abu-Ghannam \& Shaw transition, transition after laminar separation, Head with Ludwieg--Tillmann, the $H_{12}=2$ criterion, Squire--Young drag), all thicknesses and shape factors, the two bubble treatments of the second attempt, the outer flow and interaction of the third, and the checks against exact solutions.",
    r"Build it with \texttt{g++ -std=c++17 -O2 -o ibl\_airfoil ibl\_airfoil.cpp}. For example, \texttt{ibl\_airfoil naca2412\_upper.csv naca2412\_lower.csv 2200000 -{}-trip 0.05} gives the first attempt for the NACA 2412, and \texttt{ibl\_airfoil -{}-shape naca2412\_shape.csv 2200000 -{}-cl 1.33 -{}-trip 0.05} the third.",
    r"The attached \texttt{airfoil\_code.zip} contains it with all inputs and a script that runs all calculations of this paper made with it.",
    r"\lstinputlisting[language=C++]{listings/ibl_airfoil.cpp}",
]
(rep / "appendix_code.tex").write_text("\n".join(code) + "\n")

docs = [d for d in ["final_report"] + [d for d, v in (("stage3_report", "stage3_values.tex"), ("stage4_report", "stage4_values.tex")) if (rep / v).exists()] if (rep / f"{d}.tex").exists()]
if docs: from pypdf import PdfReader
for doc in docs:
    for _ in range(2):
        r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{doc}.tex"],
                           cwd=rep, capture_output=True, text=True)
        if r.returncode:
            print(r.stdout[-3000:]); raise SystemExit(f"pdflatex failed: {doc}")
    log = (rep / f"{doc}.log").read_text(errors="replace")
    undefined = [l for l in log.splitlines() if "undefined" in l.lower() or "Overfull \\hbox" in l and "pt too wide" in l and float(l.split("(")[1].split("pt")[0]) > 20]
    for l in undefined: print("WARN", doc, l)
    print(doc, "pages", len(PdfReader(rep / f"{doc}.pdf").pages))
