# SL₂ の log Calabi–Yau 開部分と補空間問題

2026-12-26 / v0.147（独立稿・研究資料）／分類稿・補論集・次数評価 v0.146

[研究方針](00_research_plan.md) · [作業指示](AGENTS.md) · [研究ノート](01_research_notes.md)

滑らかな射影 SNC 対 $(Y,B)$ で $K_Y+B\sim0$、$U=Y\setminus B$ と書ける $U\subset\mathrm{SL}_2(\mathbb C)$ を、抽象代数多様体として分類する。埋め込みを固定した同値は別の問題である。

## 読む順序

| 文書 | 内容と参照先 |
| --- | --- |
| [分類稿](papers/sl2-logcy.tex) | 1頁の定理1.1、2頁の[分類図](papers/sections/classification-tree.tex)、5–7頁の先行研究との比較、8頁の目次から六項の実現条件と同型判定をたどる。[第46節](papers/sections/summary.tex)で網羅性と分離を証明する。定理1.2と[交換の公式](papers/sections/swap.tex)は補空間問題の例。 |
| [二次曲面に沿うアフィン修正](papers/quadric-modifications.tex) | 分類を用いずに読める独立稿。定理3.1は微分同相型。次数三以上では定理9.1が円錐近傍の埋め込みと標準球面との双正則同型を排除する。定理1.1は下に有界な固有狭義多重劣調和函数が定める形式について、全空間から境界のない三次元多様体の標準余接束へのシンプレクティック埋め込みを排除する。 |
| [開部分の幾何とアフィン修正](papers/complements.tex) | 補論集。C1–C2 は次数と円錐曲線束、C3–C4 は表示と数値条件を明記した局所模型、C5 は周囲の認識、C6 は一致する端の局所模型、C7–C8 は三極と節点の別の議論、C9–C11 は例外面、対合、加法群作用。 |
| [行列座標と次数の制約](papers/degree-estimates.tex) | 分類に使わない代数的な必要条件を収めた研究資料。D1–D23 の節番号を使う。 |

補空間問題だけを読む場合は、定理1.2から第4–6節に進める。[構成とホモトピー型](papers/sections/family.tex)、[一般ファイバーからの係数の復元](papers/sections/period.tex)、[交換写像と特異スキーム](papers/sections/swap.tex)で証明が完結する。単元階数二の分類も第2–3節で完結する。[式 (3.1)](papers/sections/conic.tex) は三次ホモロジーから判別曲線の種数と端の数を同時に制限する。

[序論第1.3節](papers/sl2-logcy.tex)と[文献の比較](01_research_notes.md#先行研究と本稿の境界)では、SNC 補集合の既知の分類、平面の補空間問題、二列の交換と Fricke 型の同型分解の適用範囲を記す。[系3.3](papers/sections/conic.tex)は、平面の既約曲線の補空間が厳密なら曲線は標準双曲線と同値になることを示す。補空間の同型自体が平面に延びるとは限らない。

楕円型では、[第12節](papers/sections/ends.tex)で境界の Picard 数から末端を決める。[補題13.3](papers/sections/defect.tex)は二次式の鉛筆を二通りに数え、判別曲線の分岐と節点が Euler 数をどれだけ減らすかを求める。

一般の二列の同型は、[補題5.2](papers/sections/period.tex)で函数体上の座標を交換し、[補題36.1](papers/sections/rows.tex)で垂直付値を調べてアフィン化への延長を判定する。[系39.12](papers/sections/nonaffine-iso.tex)で交換を有限回で打ち切れる理由を示す。[定理37.3](papers/sections/polyrow.tex)は、多項式グラフの列を持つ厳密な二列なら、アフィン性や除去直線の位置によらず判別曲線を標準双曲線に移せることを示す。

[定理26.6](papers/sections/exceptional-deformation.tex)は輪型の両端で根の周期が一に特殊化しないことを示す。[Fricke 型](papers/sections/fricke.tex)では根の周期の積を円錐曲線束の四次式の判別式に同定して、零ファイバーの滑らかさを導く。二列では同じ列の二根の比に適用し、零と無限遠での原始性と分離を得る（[定理39.1](papers/sections/criterion.tex)）。[補題45.1](papers/sections/lens-sheaf.tex)は、清浄な二重点の円を持つレンズ空間の完全浸入を二指標で排除する。両証明の検証範囲と引用の使い方は[研究ノート](01_research_notes.md)を参照。

分類稿の[系46.3](papers/sections/unmarked-model.tex)は、再埋め込みを許したアフィン二列の表示 (P) と、全ての $\deg p\ge3$ について $B_p\not\simeq\mathrm{SL}_2$ となる条件 (B) の同値を証明する。[系46.5](papers/sections/summary.tex)で六項の網羅性もこの二条件と同値になる。ここまで独立稿を使わず、定理1.1の証明で定理46.4（独立稿の定理9.1）から (B) を得る。楕円型と $D_4$ 型の分類に必要な証明はそれぞれ第11–14節、第18・26–29節にある。周囲を指定しない二つの関連稿との比較は[補論C5](papers/sections/intrinsic-open.tex)に置いた。補論集と次数評価の結論を分類の前提にしていない。

[独立稿の全証明の検証](01_research_notes.md#独立稿の全証明の検証)には18証明、中心の局所記述、注意5.5の点検結果を記した。[系5.4](papers/sections/quadric-cones.tex)は移送後の三サイクルが整数ホモロジーの生成元になることを示す。[命題6.1](papers/sections/cone-descent.tex)は尖点の局所計算と式(6.2)の余茎による射の比較を用いる。[補題8.2](papers/sections/cone-transport.tex)は全頂点に共通の接触イソトピーで台の芽を比較する。定理9.1で使うのは移送自体とこの二つの比較であり、整数類の原始性は別の帰結である。

[分類稿の論理点検の範囲](01_research_notes.md#分類稿の論理点検の範囲)に第1–46節の検討箇所と、独立稿を使う段階を記す。第20節では根格子の指標を最短の代表で扱い、[補題41.5](papers/sections/marked-quadric.tex)では二次曲面と三次模型に共通な降下の条件を取り出した。現段階は内部点検までである。外部査読、形式証明、先取性の確定は行っていない。[研究方針](00_research_plan.md#分類稿の検証順序)に査読時の重点を記す。

## 組版

LuaTeX-ja、Harano Aji、TikZ、xr-hyper、BibTeX、latexmk を含む TeX Live を用いる。リポジトリ直下で次を実行する。独立稿だけを組版する場合は一行目だけでよい。補論集は分類稿の、次数評価は分類稿と補論集の補助ファイルを読む。この三冊は次の順序で組む。

~~~sh
latexmk -norc -r .latexmkrc papers/quadric-modifications.tex
latexmk -norc -r .latexmkrc papers/sl2-logcy.tex
latexmk -norc -r .latexmkrc papers/complements.tex
latexmk -norc -r .latexmkrc papers/degree-estimates.tex
~~~

出力は build/ にある同名の PDF と SyncTeX。VS Code ではリポジトリを開き LaTeX Workshop の既定レシピを使う。二稿が共有する[二チャート表示](papers/sections/quadric-atlas.tex)と[ポテンシャルの比較](papers/sections/exact-spheres.tex)を編集したときは両方を組み直す。

四冊を組んだ後、PyMuPDF 1.26.6 を使って次の[組版検査](scripts/verify_manuscripts.py)を実行できる。組版と文献のログ、SyncTeX、本文の余白、目次全46節、PDF 内と冊子間のリンク先、独立稿の定理9.1と分類稿の定理46.4を含む主要な参照番号を調べる。独立稿だけを組んだ場合は下のコマンドに `--quadric-only` を付ければ、独立稿に限って命題6.1、式(6.2)、補題8.2などの番号と組版を検査できる。外部 URL の到達性とエディタの操作は検査の対象外である。

~~~sh
python3 -I -B scripts/verify_manuscripts.py
~~~

## 検算

Python 3 と SymPy 1.14.0 で確認した。次のループは[Fricke 型の行列式と各根対の恒等式](scripts/check_recognition.py)、[分裂時の重みの相殺と無限遠の巡回](scripts/check_cycle.py)、[交換同型と特異スキーム](scripts/check_swap.py)、[楕円型の鎖の交点公式と三重根を持つ鉛筆](scripts/check_elliptic.py)、[二列の交換の周期・打ち切りと第40節の等方射線・四回目の交換](scripts/check_exchange.py)、[二チャートと円錐](scripts/check_unmarked.py)、[二列と端](scripts/check_affine_ends.py)、[零上の方向・根の重複度と三候補](scripts/check_zero_candidates.py)、[第44節の二次形式・合同式と補論C8の別証](scripts/check_node.py)、次数評価の計算を含む21本を実行する。三次模型の二つの掲載コードは [check_cubic_pell.py](scripts/check_cubic_pell.py) が読み込む。

~~~sh
for f in scripts/check_*.py; do python3 -I -B "$f" || exit 1; done
~~~

独立稿の検算だけを行うには `python3 -I -B scripts/check_unmarked.py` を実行する。一般係数の次数 $3\le L\le10$ の二チャートと三次変換、$R=20$ での補題5.2の三例（実根分離と向き）、Darboux 座標、前面、二指標、射の微分の行列式、系5.6の二導分、命題6.1の尖点の狭義接触変換、補題8.2の高さに依存する接触 Hamiltonian の場と倍率、研究ノートの正の接触流の前面の横断交差を扱う。

別冊の係数の正値性と有理区間の被覆は、本文中の次のコードでも再現できる。

~~~sh
for f in line-edge-potential line-third-small-jump; do
  sed -n '/^\\begin{verbatim}/,/^\\end{verbatim}/p' "papers/sections/$f.tex" | sed '1d;$d' | python3 -I -B - || exit 1
done
~~~

これらは特定の恒等式と有限範囲の列挙を調べる。超局所層の比較や分類全体の証明の検査ではない。[explore_d5_weight.py](scripts/explore_d5_weight.py) は任意の探索用で、証明にも上の検算一式にも含めない。
