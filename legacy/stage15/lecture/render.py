"""Convert the lecture to native LaTeX math and produce a Chinese print PDF.
Ordinary use needs Pandoc and XeLaTeX with the named fonts. For a minimal
TeX install one can set TEXINPUTS/TEXFORMATS and use --xdv.
"""
from pathlib import Path
import argparse, re, subprocess
HERE=Path(__file__).resolve().parent
PRE=r"""\documentclass[12pt,a4paper]{article}
\usepackage{fontspec,amsmath,amssymb,unicode-math,geometry,booktabs,longtable,array,calc,xcolor,hyperref,fancyhdr}
\setmainfont{Noto Serif CJK SC}
\setsansfont{Noto Sans CJK SC}
\setmonofont{DejaVu Sans Mono}
\setmathfont{Latin Modern Math}
\XeTeXlinebreaklocale "zh"
\XeTeXlinebreakskip=0pt plus 1pt
\geometry{left=20mm,right=20mm,top=24mm,bottom=21mm,headheight=15pt,headsep=8mm}
\definecolor{ink}{HTML}{153B43}\definecolor{jade}{HTML}{446D73}
\hypersetup{colorlinks=true,urlcolor=jade,linkcolor=ink,pdftitle={无限立方格 SU(2) 第一激发能的认证},pdfauthor={研究讲稿}}
\pagestyle{fancy}\fancyhf{}\fancyhead[L]{\color{jade}\sffamily\small 格点规范理论}\fancyhead[R]{\color{jade}\sffamily\small 三空间维\quad /\quad 激发谱 Bootstrap}\fancyfoot[R]{\sffamily\color{jade}\small\thepage}
\setlength{\parindent}{0pt}\setlength{\parskip}{5pt plus 1pt minus .5pt}
\setlength{\abovedisplayskip}{7pt}\setlength{\belowdisplayskip}{7pt}
\setlength{\emergencystretch}{2em}
\renewcommand{\arraystretch}{1.27}\setlength{\tabcolsep}{4pt}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newcommand{\sect}[1]{{\sffamily\bfseries\color{ink}\fontsize{21}{29}\selectfont #1\par}\vspace{2mm}}
\newcommand{\titl}[1]{{\sffamily\bfseries\color{ink}\fontsize{23}{31}\selectfont #1\par}\vspace{3mm}}
\begin{document}
"""
def render(out,xdv):
    out=out.resolve();pieces=[]
    for part in (HERE/'讲稿.md').read_text().split('<!--PAGE-->'):
        t=subprocess.run(['pandoc','-f','markdown+tex_math_dollars','-t','latex','--no-highlight','--wrap=none'],input=part,text=True,capture_output=True,check=True)
        if t.stderr:raise ArithmeticError(t.stderr)
        s=re.sub(r'\\label\{[^}]*\}','',t.stdout).replace(r'\subsection{',r'\sect{').replace(r'\section{',r'\titl{')
        s=s.replace(r'\begin{longtable}',r'{\small\begin{longtable}').replace(r'\end{longtable}',r'\end{longtable}}')
        pieces.append(s)
    tex=out.parent/'lecture.tex'
    tex.write_text(PRE+'\n\\clearpage\n'.join(pieces)+'\n\\end{document}\n')
    cmd=['xelatex',*(['-no-pdf'] if xdv else []),'-interaction=nonstopmode','-halt-on-error',tex.name]
    for i in range(2):
        with (out.parent/'typeset.log').open('w') as log:
            subprocess.run(cmd,cwd=tex.parent,stdout=log,stderr=log,check=True)
    if xdv:subprocess.run(['xdvipdfmx','-o',str(out),tex.with_suffix('.xdv').name],cwd=tex.parent,check=True)
    elif out!=tex.with_suffix('.pdf'):out.write_bytes(tex.with_suffix('.pdf').read_bytes())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('--xdv',action='store_true')
    a=p.parse_args();render(a.out,a.xdv)
