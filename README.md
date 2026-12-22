# SL₂ の log Calabi–Yau 開部分と補空間問題

2026-12-22 / v0.12　研究草稿

[研究方針](00_research_plan.md)から再開する。[主原稿](papers/sl2-logcy.tex)と[研究ノート](01_research_notes.md)をこのリポジトリの main で管理する。

複素アフィン二次曲面 $G=\{xb+rz=1\}$ の Zariski 開部分で、滑らかな射影 SNC コンパクト化の被約境界が反標準因子になるものを、抽象代数多様体の同型で分類する。

**完全分類に向けた到達点。** 単元階数二以上と階数一の楕円型は分類できた。階数一の輪型では、一般点上の曲面の境界直交格子を $A,D,E$ 型に分け、次の範囲で全空間を決定した。いずれも草稿での証明である。

- [第15節](papers/sections/positive.tex)・[第16節](papers/sections/holes.tex)で、アフィン化との差は互いに交わらない滑らかなアフィン直線に限られ、差を持ち得るのは $A$ 型だけと示す。
- [第17節](papers/sections/reducible.tex)で可約ファイバーがある全ての場合を扱う。二つなら可約値の比を反転で割ったものが完全不変量。一つなら平面内の $\mathbb C^*$ の埋め込みを用いて厳密性・同型・追加で除ける直線を判定する。抽象データからの実現には周囲の三次元多様体 $G_F$ が $G$ と同型という条件が残る。
- [第18節](papers/sections/fricke.tex)と[第19節](papers/sections/nodal.tex)で、無限遠に沿って零因子の射影閉包が滑らかな二次式を比較する。無限遠が横断する滑らかな二円錐曲線なら $D_4$ 型の五次元族を Fricke 方程式で分類できる。既約一節点曲線なら $D_5$ 型の一般曲面を持つが、どの射影 SNC 模型でも厳密性は実現できない。この障害は任意の $r\ge5$ について $D_r$ 型の一族に及ぶ。
- [第20節](papers/sections/base.tex)で、可約値がない輪型について、単元の取り替え $t'=\kappa t^{\pm1}$ が一般点上で有限個に限られることを示す。例外は二列の $A$ 型のうち両方の方程式が二項式で係数が単項式になる場合である。
- [第21節](papers/sections/ruling.tex)と合わせると、$E$ 型の同型候補は有限個で、$D_r$ 型（$r\ge5$）では各系列の回転指数の解が空、一点、全整数のいずれかに限られる。後者の自己同型群の有限性は二重切断の係数の零点で判定できる。これらの型そのものの実現・非存在は未解決である。
- [第22節](papers/sections/parabolic.tex)・[第23節](papers/sections/charge.tex)・[第24節](papers/sections/signed.tex)で三次コホモロジーの消滅から各局所モノドロミーの階数の和を求め、無限遠の固定部分と両端の符号付き置換を制限する。
- **[定理27.1](papers/sections/quartic.tex)で $D_4$ 型の全体が第18節の五次元族に一致することを示す。** [第25–26節](papers/sections/words.tex)で全ての有限値にわたる一つの方程式を作り、三つの鉛筆の四次判別式から次数を決定する。除く因子は滑らかで、全ての同型が $G$ に延長する。
- [第28節](papers/sections/axes.tex)で二列の周囲の座標環を二本の有理曲線から復元する。[第29節](papers/sections/binomial.tex)では第20節の二項式の場合にアフィン化を同型で分類する。従って可約値なしの輪型で全空間の同型が誘導する底の変換は常に有限個である。全ての表示の $G$ への実現と直線の除去条件は未決定である。
- [第30節](papers/sections/constant.tex)で分岐値が有限部分で衝突しない高階数の $D_r$ 型を二通りに絞る。[第31節](papers/sections/six.tex)の両端の移動格子の原始性と[第32節](papers/sections/vertex.tex)の付値による射影性の障害で、**分岐値の衝突がない $D_r$ 型（$r\ge5$）を全て排除した**。第31節では $E$ 型の無限遠の作用も放物部分群の Coxeter 元に制限する。
- [第33節](papers/sections/collision.tex)で分岐値の衝突は唯一の有限値で起こり、開曲面の二次ホモロジーへの作用はそこで無限位数であることを示す。[第34節](papers/sections/deeper.tex)の二次式の鉛筆と[第35節](papers/sections/growth.tex)の無限遠での下界から、固定直線を持つ場合だけが残る。
- [第36節](papers/sections/four.tex)では零に向かう四根を Weierstrass 多項式で切り出し、Fricke 三次曲面への局所的な帰着で排除する。[第37節](papers/sections/line.tex)と[反復の計算](papers/sections/lineend.tex)、[第38節](papers/sections/double.tex)で固定直線を扱う。**定理38.3により $D_r$（$r\ge5$）が実現すれば、分岐値の差の平方の唯一の零点は重複度五以上で、そこで少なくとも五つの退化値が零に集まる。** 固定直線が単純な場合と重複する場合に分けた必要条件であり、存在は未確定。
- [命題37.4](papers/sections/remainder.tex)で単純な固定直線の二つの軸を比較し、余分な平面を持たない場合を排除した。[第39節](papers/sections/weight.tex)で重複直線の $p=1$ を排除し、[定理40.1](papers/sections/logslope.tex)では根の周期の対数微分を用いた。**$r\ge6$ で分岐指数は $5\le e\le49$、単純な固定直線なら $r=5$ も含めて $e\le20$ となる。** $D_5$ の重複直線では $e-2p\le41$ で、系40.3により規格化後の Laurent 多項式の指数が有界である。
- [第42節](papers/sections/ambient.tex)で、周囲の多様体が $G$ と同型かという実現問題を穴あき平面上の $\mathbb G_a$ 束の類の長さと留数で整理した。類の長さが一なら $G$、留数が零なら $G$ でない。長さ二で留数が非零の全空間 $X_*$ は一つに決まる。**研究ノートの一列の最小試験例と定理29.1の第三行は、ともに $X_*\simeq G$ かという一つの問題に帰着する。** $X_*\simeq G$ なら $G$ 上に線形化できない $\mathbb G_m$ 作用がある。除去直線と零点のない $q$ を持つ一列のデータを二系列に分類し、定理29.1の各表示の周囲の候補を第28節の制約で決定した。$X_*$ などの認識は未決定。
- [第43節](papers/sections/standard.tex)で、周囲の曲線 $\Gamma$ が標準双曲線と同値な一列の場合を完全に分類した。Jung--van der Kulk の分解を双曲線の両端の極の位数で追うと、端の条件から自己同型は三角変換一回とアフィン変換の合成に限られる。**結果は $G=\{AB=PQ-1\}$ で $y=pq+c$、(I) $p=P+\gamma,\ q=Q+H(P)$、(II) $p,q$ がともに一次式（四次元族）の二つの正規形で、条件は $y|_\Gamma$ の零点の単純性だけ（定理43.3）。** 同型判定と除去直線も決めた。**双曲線予想（$G_F\simeq G$ なら $\Gamma$ は標準）のもとで、これが一列の場合の全てであり $X_*\not\simeq G$ となる（系43.7）。** 予想自体は未解決で、$\C^3$ の類似は Kaliman の定理から従う。

**高階数の $D_r$ 型の同型判定。** [第41節](papers/sections/bounded.tex)では、実現する厳密な開部分同士について次を示す。$s$ は分岐値が衝突する単元の値である。

| 条件 | 抽象同型の判定 | 周囲の $G$ への延長 |
| --- | --- | --- |
| $s=0$ | 各階数で次数の有界な表示があり、規格化した退化値の方程式と平方条件で判定（定理41.3） | 延長する同型は系41.6で判定。延びない自己同型がある |
| $s\ne0$ | 単元の取り替えは $t'=(s'/s)t$ に限られ、交換と定数倍で係数を比較（定理41.4） | 全同型が一意に延び、自己同型群は位数四以下の可換群（系41.5） |

この二つの間に同型はない。どの係数が実現するかは未解決である。

**定理1.2の楕円型の分類。** 単元階数一のとき、一般ファイバーの交叉形式の根基の階数が二なら、適切な座標で次の形に限られる。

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
python3 scripts/check_cycle.py
python3 scripts/check_recognition.py
python3 scripts/check_standard.py
```

出力は `build/sl2-logcy.pdf` と `build/sl2-logcy.synctex.gz`。VS Code ではリポジトリ全体を開き LaTeX Workshop の既定レシピを使う。[検算](scripts/check_swap.py)は Python 3 と SymPy（1.14.0 で確認）を使用する。二つの除算の剰余、交換と逆写像、Jacobian イデアルを有限範囲で確認する。一般の証明は第6節にある。 [楕円型の検算](scripts/check_elliptic.py)では鎖の多重度と切断の係数、五次式の行列式表示、判別式の次数と最高次係数を有限例で確認する。 [輪型の検算](scripts/check_cycle.py)では Fricke 方程式と対合、節点の二次式の変換、円錐曲線束の行列式と平方完成を記号的に、付値の傾きの不等式と四次判別式の次数・最高次係数を有限範囲で確認する。第30–32節では分裂座標のノルム、偶数階の六例、例外型の部分図形、頂点での変数変換と持ち上げの指数の不等式を確認する。第33–35節では一般のノルムと逆変換、二次式の鉛筆と両軸の判別式、四次被覆での重みの置換を検算する。第36–38節では Vieta 変換、正則函数の漸化式、四次 Pfaffian、二度目の除算と判別式を記号的に、次数の上界を有限範囲で検算する。二軸の変換での臨界値・交代行列と、第40節の鏡映による根の置換・数値評価、第41節の規格化、座標交換、対角変換の恒等式も確認する。 [認識問題の検算](scripts/check_recognition.py)では第42節の $\mathbb G_a$ 作用の局所冪零性、Čech 類・留数・長さ、$V_1$ の二つの表示、二系列の方程式と留数を記号的に、第28節の制約を満たす規格化と周期の双線形形式の階数を有限範囲で確認する。 [標準双曲線の検算](scripts/check_standard.py)では補題43.4をランダムな語で、定理43.3の両端のベクトル・(II) で $\deg h\ge2$ が落ちることを記号的に、命題43.5の同型を陰方程式で確認する。
