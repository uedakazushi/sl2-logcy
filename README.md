# SL₂ の log Calabi–Yau 開部分と補空間問題

2026-12-26 / v0.135（日本語研究草稿）

[研究方針](00_research_plan.md) · [作業指示](AGENTS.md) · [研究ノート](01_research_notes.md)

滑らかな射影 SNC 対 $(Y,B)$ で $K_Y+B\sim0$、$U=Y\setminus B$ と書ける $U\subset\mathrm{SL}_2(\mathbb C)$ を、抽象代数多様体として分類する。埋め込みを固定した同値は別の問題である。

## 読む順序

| 文書 | 内容と参照先 |
| --- | --- |
| [分類稿](papers/sl2-logcy.tex) | 2頁の[分岐図](papers/sections/classification-tree.tex)から[定理58.3](papers/sections/summary.tex)の六項をたどる。第六項は二列の四族。定理1.1と[交換の公式](papers/sections/swap.tex)は補空間問題の例。 |
| [二次曲面に沿うアフィン修正](papers/quadric-modifications.tex) | 分類を用いずに読める独立稿。定理3.1は微分同相型、定理9.1は次数三以上での双正則非同型。定理1.1は完全シンプレクティック同型も排除する。 |
| [行列座標と次数の制約](papers/degree-estimates.tex) | 分類に使わない代数的な必要条件を収めた研究資料。D1–D23 の節番号を使い、定義と準備結果は分類稿を参照する。 |

分類稿の[系55.3](papers/sections/unmarked-model.tex)は、再埋め込みを許したアフィン二列の表示 (P) と、全ての $\deg p\ge3$ について $B_p\not\simeq\mathrm{SL}_2$ となる条件 (B) の同値を証明する。[系58.5](papers/sections/summary.tex)で六項の網羅性と結び付く。分類稿の定理55.4は独立稿の定理9.1を引用する。楕円型と $D_4$ 型の分類に必要な証明はそれぞれ第11–14節、第18・25–27節にある。周囲を指定しない二つの関連稿の結果は[第44節](papers/sections/intrinsic-open.tex)で比較する。

いずれも原稿に記載した証明であり、専門家による全体の独立検証、形式証明、新規性の確定は未了である。独立稿の仮定と確認箇所は[研究方針](00_research_plan.md)を参照。

## 組版

LuaTeX-ja、Harano Aji、TikZ、xr-hyper、BibTeX、latexmk を含む TeX Live を用いる。リポジトリ直下で次を実行する。独立稿だけを組版する場合は一行目だけでよい。別冊は分類稿の補助ファイルを読むため、分類稿の組版完了後に実行する。

~~~sh
latexmk -norc -r .latexmkrc papers/quadric-modifications.tex
latexmk -norc -r .latexmkrc papers/sl2-logcy.tex
latexmk -norc -r .latexmkrc papers/degree-estimates.tex
~~~

出力は build/ にある同名の PDF と SyncTeX。VS Code ではリポジトリを開き LaTeX Workshop の既定レシピを使う。二稿が共有する[二チャート表示](papers/sections/quadric-atlas.tex)と[ポテンシャルの比較](papers/sections/exact-spheres.tex)を編集したときは両方を組み直す。

## 検算

Python 3 と SymPy 1.14.0 で確認した。次のループは[交換同型](scripts/check_swap.py)、[二チャートと円錐](scripts/check_unmarked.py)、[二列と端](scripts/check_affine_ends.py)、別冊の計算を含む20本を実行する。三次模型の二つの掲載コードは [check_cubic_pell.py](scripts/check_cubic_pell.py) が読み込む。

~~~sh
for f in scripts/check_*.py; do python3 -I -B "$f" || exit 1; done
~~~

別冊の係数の正値性と有理区間の被覆は、本文中の次のコードでも再現できる。

~~~sh
for f in line-edge-potential line-third-small-jump; do
  sed -n '/^\\begin{verbatim}/,/^\\end{verbatim}/p' "papers/sections/$f.tex" | sed '1d;$d' | python3 -I -B - || exit 1
done
~~~

これらは特定の恒等式と有限範囲の列挙を調べる。超局所層の比較や分類全体の証明の検査ではない。[explore_d5_weight.py](scripts/explore_d5_weight.py) は任意の探索用で、証明にも上の検算一式にも含めない。
