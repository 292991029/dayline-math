# Reproducing the article

Work from the directory containing `reproduce.py`. All input distributions and portfolios are defined in the paper. Neither market data, cloud credentials nor a remote solver are used. Paper and supplement PDFs are included. TeX is unnecessary for the computational checks.

## 1. Verify an extracted release

```text
python -X utf8 -B checks/integrity.py
python -X utf8 -B reproduce.py --quick --verbose
```

The first command checks the SHA-256 digests and the source files reachable from all four TeX entry points. Run it before editing or recompiling an extracted package. The second command uses the Python standard library only and works in both the release and the source tree. It is the default if neither mode is specified. Python 3.10 or newer is recommended. On the reference Windows machine it took a few seconds with Python 3.13.8.

| Script under `checks/` | Scope |
| --- | --- |
| `manuscript.py` | Extract the paired English and Chinese passages, compare multisets of inline formulae and the ordered keys of citations and references, and catch dangling references. Compare the actual TeX numerical rows in Tables 2, 3 and S1 with rational solutions and enclosures. |
| `exact_menus.py` | Verify two finite games on all 9,261 and 15,625 ordered triples. Read the supplied strategies and verify the deletion and spectral bounds using rational arithmetic. |
| `from_appendix.py` | Recreate the strategies from the active submatrices in Appendix A using rational linear algebra. Check 26 values and 39 leading principal minors against the independent certificate files. |
| `certified_constants.py` | Use rational interval bounds and bisection for the radial optimum and limiting constant in Supplement B. |
| `bounds.py` | Compute the variances of the introductory example, the constants for uniform balls in dimensions 2 through 128, radial derivative factors and the possible sums of fewer than n identical-law atoms for n from 3 to 64. |
| `extensions.py` | Check the overlap bound, finite counts, 77 finite moment examples and the three 37-state marginals. Test 13 games on all 50,653 ordered triples, including exact primal marginal counts and dual lower bounds. |

The comparison of formulae allows a different word order in the two languages. It cannot establish semantic equivalence or the validity of a proof. The Stieltjes experiment with finite products is not a numerical proof for the infinite product. The count checks sample finitely many sizes only.

## 2. Additional floating-point checks

```text
python -X utf8 -B reproduce.py --full
```

The full mode also needs NumPy and SciPy. Reference versions were Python 3.13.8, NumPy 2.2.3 and SciPy 1.16.3. The two numerical scripts took approximately 5 and 9 seconds respectively on this machine. Timings and final digits vary by computer and version. If a fresh environment needs the numerical libraries, the reference dependencies are `numpy==2.2.3` and `scipy==1.16.3` for Python 3.13.

The command runs `verify_revision.py` and `menu_loss.py` in a temporary copy. It reruns unrestricted linear programmes for the finite games, checks angular and onset calculations, and tests small-scale and prescribed-covariance constructions. It compares regenerated `revision_checks.json`, `menu_loss.json` and `risk_d3.csv` with the included copies without overwriting them. Numerical tests have tolerances. Nonidentical bytes with checks passing are reported separately. For `menu_loss.json`, the script also reports the number and largest absolute difference of the floating-point entries. In one single-threaded run only `near[28].common_distance` changed, by about 2.17 × 10⁻¹⁹. The rational certificates do not use this value. Solver failures or failed checks stop the run. The rational game certificates, not a solver tolerance, justify the strict inequalities.

## 3. Optional regeneration

Use a working copy for these commands, which write files.

```text
python -X utf8 -B checks/exact_menus.py --rebuild
python -X utf8 -B checks/verify_revision.py
python -X utf8 -B checks/menu_loss.py
python -X utf8 -B checks/render_figure.py
```

The first command regenerates the exact JSON inputs. The next two regenerate numerical output. The last reads `checks/risk_d3.csv` and writes `figures/variance.pdf` using the Vera fonts distributed with ReportLab. The figure used Python 3.12.16 with ReportLab 4.4.10 in a separate environment. The numerical and drawing steps may use different interpreters. The figure is a vector plot of calculated values.

## 4. Build the PDFs

Run the following from this directory. Both editions use the standard article class with Tectonic 0.17.0 (XeTeX). Omit `-C` for a first run that needs to retrieve public TeX packages. The Chinese branch uses SimSun and SimHei when available and otherwise requests the Fandol fonts in TeX Live. Font and TeX versions can change line and page breaks.

```text
tectonic -C --untrusted --keep-logs main-en.tex
tectonic -C --untrusted --keep-logs main-zh.tex
tectonic -C --untrusted --keep-logs supplement-en.tex
tectonic -C --untrusted --keep-logs supplement-zh.tex
```

PDF creation dates and trailer IDs may change on rebuilding. To assess layout, compare rendered pages rather than rebuilt byte streams.

## 中文速查

解压后先运行第 1 节的两条命令。第一条检查压缩包内的文件摘要及四个入口引用的 TeX 文件。第二条只用 Python 标准库，核对译文公式、实际排版表格、分数证书、严格区间和异质边缘算例。第 2 节的完整模式会另跑 NumPy 与 SciPy 检验，临时副本中的结果会与随包文件比对。第 3 节是可选的重新生成步骤，会写入工作副本。四个论文 PDF 的入口见第 4 节。更改源码后应按需重编译并核对排版。
