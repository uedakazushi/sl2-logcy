# SL₂ の log Calabi–Yau 開部分と補空間問題

2026-12-22 / v0.2　研究草稿

[研究方針](00_research_plan.md)から再開する。[主原稿](papers/sl2-logcy.tex)と[研究ノート](01_research_notes.md)をこのリポジトリの main で管理する。

複素アフィン二次曲面 $G=\{xb+rz=1\}$ の Zariski 開部分で、滑らかな射影 SNC コンパクト化の被約境界が反標準因子になるものを、抽象代数多様体の同型で分類する。

**中心結果は定理1.2の楕円型の分類。** 単元階数一のとき、一般ファイバーの交叉形式の根基の階数が二なら、適切な座標で次の形に限られる。

$$
U=\left\{\,\sum x_i^2=1,\quad \sum\alpha_i x_i^2+\sum\mu_i x_i\ne0\,\right\}.
$$

四つの $\alpha_i$ は相異なり、除く因子は滑らかである。この二条件は十分でもある。完全不変量は順序を忘れた四組 $(\alpha_i,\mu_i^2)$ を重み $(1,2)$ で同時にスカラー倍する作用で割ったもの。一般の自己同型群は自明で、同型類の族は七次元になる。

- [第11節](papers/sections/elliptic.tex)と[第12節](papers/sections/ends.tex)でアフィン性、次数四の del Pezzo 曲面への完備化と同型の延長を示す。[第13節](papers/sections/reconstruction.tex)で任意次数から二次式へ帰着し、[第14節](papers/sections/quadrics.tex)で同型と自己同型群を決定する。
- [定理2.1](papers/sections/open.tex)と[定理3.1](papers/sections/conic.tex)では、単元階数が二以上なら開部分はアフィンとなり、トーラスと明示した円錐曲線束で尽くされる。元の補集合に SNC 性を課さない。
- [第4節](papers/sections/family.tex)と[第5節](papers/sections/period.tex)では、階数一で二列の点配置を持つ族について、非アフィンな開部分を含めて同型を判定する。任意の次元の下限を指定すると、その次元以上で微分同相型が一定、同型類が相異なる族がある。
- [定理1.1の証明](papers/sections/swap.tex)では二列を交換する同型を構成する。滑らかな既約因子と特異な既約因子が同型な厳密 log CY 補空間を持つ。この系列は全て $S^1\vee S^3\vee S^3$ のホモトピー型を持ち、同型類は順序なし次数対と係数で決まる。
- [第7節](papers/sections/structure.tex)で単元階数一を楕円型と輪型に分ける。輪型では[第8節](papers/sections/trace.tex)が整数モノドロミーを制限し、[第9節](papers/sections/recognition.tex)が一般点上の境界直交格子から分裂トーラスの存在を判定する。分裂トーラスを含まない $D_4$ の例もある。
- [定理10.3](papers/sections/necessity.tex)では、二列の族の厳密 log CY 性を二つの多項式の非零根の単純性で判定する。原点での重根は許される。

単元階数一の輪型について全空間の分類は未完成。各結果は草稿での証明であり、先取性の判断は保留している。[toric4-mirror](https://github.com/uedakazushi/toric4-mirror) の研究モノグラフの代数幾何の部分と関係するが、この研究では wrapped HMS を前提としない。

## 組版と検算

LuaTeX-ja、Harano Aji、BibTeX を含む TeX Live と latexmk を使う。リポジトリ直下で次を実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/sl2-logcy.tex"
python3 scripts/check_swap.py
python3 scripts/check_elliptic.py
```

出力は `build/sl2-logcy.pdf` と `build/sl2-logcy.synctex.gz`。VS Code ではリポジトリ全体を開き LaTeX Workshop の既定レシピを使う。[検算](scripts/check_swap.py)は Python 3 と SymPy（1.14.0 で確認）を使用する。二つの除算の剰余、交換と逆写像、Jacobian イデアルを有限範囲で確認する。一般の証明は第6節にある。 [楕円型の検算](scripts/check_elliptic.py)では鎖の多重度と切断の係数、五次式の行列式表示、判別式の次数と最高次係数を有限例で確認する。
