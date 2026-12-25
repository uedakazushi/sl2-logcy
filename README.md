# SL₂ の log Calabi–Yau 開部分と補空間問題

2026-12-25 / v0.119　研究草稿

[研究方針](00_research_plan.md)から再開する。[主原稿](papers/sl2-logcy.tex)と[研究ノート](01_research_notes.md)をこのリポジトリの main で管理する。

複素三次元アフィン二次超曲面 $G=\{xb+rz=1\}$ の Zariski 開部分で、滑らかな射影 SNC コンパクト化の被約境界が反標準因子になるものを、抽象代数多様体の同型で分類する。

**周囲を指定しない認識。** [定理44.4・系44.10](papers/sections/intrinsic-open.tex) は滑らかな連結アフィン厳密 log CY 三次元多様体 $U$ で $\operatorname{Pic}(U)=0$、単元階数一を仮定する。単元射の一般ファイバー $S$ の $H_2$ の交叉形式の根基を $R$、商を $L$ とする。次はそれぞれの族への所属の必要十分条件である（草稿での証明）。

| 族 | 一般ファイバー | $-\chi_c(U)$ | 端の条件 |
| --- | --- | --- | --- |
| 楕円型七次元族 | $\operatorname{rank} R=2,\ b_2(S)=7$ | 8 | なし |
| $D_4$ 型五次元族 | $\operatorname{rank} R=1,\ L\simeq D_4$（負定値） | 6 | 一端の $H_2$ 上の作用が恒等 |

楕円型では上界8でもよい。第二行の数を5に替えると $\mathbb A^3$ 内の滑らかな Fricke 三次曲面の補集合がちょうど得られる。端の条件は一端での有限位数に替えられる（補題44.7）。さらに $L$ の両端の固定階数の和が5以上でも十分で、この強化は定理31.8の対数変形の議論に依存する。定理44.1は周囲を入力とする別の命題である。

**端と臨界長を使わない判定。** [系44.15](papers/sl2-logcy.tex) で第二行の一般ファイバー条件の下、$N=-\chi_c(U)\le6$ なら臨界長が自動的に $N$ に等しく、[定理44.11](papers/sections/intrinsic-open.tex)の表で尽きる。[正規点の接触公式](papers/sections/intrinsic-normal.tex)と[非正規点の極の下界](papers/sections/intrinsic-pinch.tex)により、非正規値が一つあれば $N\ge10$ である。$N=5$ は上の Fricke 補集合。$N=6$ は $H_3(U,\mathbb Q)$ の交叉形式が零ならちょうど $G$ の五次元族、零でなければ式 (44.6) の種数二の族であり、階数は 4。この第三の族は端の条件を単純に削除できないことを示す。二つの表示のそれぞれで、三つのパラメータと符号作用が同型類を決める（系44.12）。

**完全分類に向けた到達点。** 単元階数二以上と階数一の楕円型は分類できた。階数一の輪型では、一般点上の曲面の境界直交格子を $A,D,E$ 型に分け、次の範囲で全空間を決定した。いずれも草稿での証明である。

- **[定理31.17で $E_6,E_7,E_8$ 型を排除した](papers/sections/exceptional-exclusion.tex)。** [両端での対数変形](papers/sections/exceptional-deformation.tex)と[有限非零値での接触次数](papers/sections/exceptional-contact.tex)により、根の周期の零と極の比較から良い還元に帰着する。零ファイバーの付値と体積形式から矛盾を得る。従って一般点上に分裂二次元トーラスが入らない輪型は $D_4$ 型だけである（定理1.6）。
- **[系40.15で $D$ 型を全て分類した](papers/sections/collision-five.tex)。** [定理40.10](papers/sections/collision-gram.tex)で階数六以上、定理40.14で階数五を除き、[定理27.1](papers/sections/quartic.tex)の $D_4$ 型の五次元族に帰着した。同型は周囲に延長する。
- **[定理48.302–304](papers/sections/leading-tube.tex)** で、最高部の各成分の双次数が $(i,i)$ の形なら、無限遠で移送した類の平方は標準次数の $-2$ 倍、管は $H_3(G,\mathbb Z)$ の生成元の二倍となる。一般ファイバーが滑らかなアフィン二次曲面なら次数は一か四。従って両模型が $G$ と同型なら、$f$ と $Y$ の最高部には $i>j$ と $i<j$ の成分がともに必要である。
- **[定理48.305・系48.306・命題48.307](papers/sections/any-moving.tex)** で、$f$ を動かす任意の加法群の最小軌道次数に三形と切断の制限を拡張した。$Y$ を固定して $f$ を動かす作用が実際にあり、$G$ と同型ならその一般軌道は線形作用に移らない。$k=\deg_G Y$ として $Y$ の開巡回被覆の交叉形式の階数は $\gcd(k,L)-1$ 以下。$Y$ を第一成分とする穿孔平面への射が三次ホモロジーの生成元を検出し、最高部の双次数の格子には $(1,-1)$ が入る。
- **[命題48.308–309](papers/sections/leading-period.tex)・[定理48.312](papers/sections/leading-ruling.tex)** で、$f$ の最高部の開巡回被覆は $H_2=0$。$Y$ の被覆で $H_2\ne0$ なら $k$ は $L$ の真の約数で、商曲線の分岐はアフィン部分で一点、指数 $e$ に対し交叉格子は $A_{e-1}(-L/k)$ の $k/e$ 個の直和。逆函数の係数 $c_{L/k}$ も消える。従って $L\le7$、素数 $L$、一般の $p$ では両被覆で $H_2=0$。
- **[命題48.314・系48.315](papers/sections/leading-pencil.tex)** で二つの最高部に共通な鉛筆を得る。$f$ では母線、または一つの可約メンバーを含む鉛筆の二通りの配置に制限される。$Y$ が二成分なら、[命題48.316–系48.318](papers/sections/leading-pair.tex)で一つの行列成分の純冪か、同じ重複度の特異な二曲線 $(q+1,q),(q,q+1)$、$q\ge2$ に限る。後者には $2q+1\mid k, k\mid L, k<L$ が必要。
- **[定理48.319–系48.327](papers/sections/common-boundary.tex)**。周囲が $G$ なら、$f,Y$ の最高部の共通成分の双次数は階数二の格子を張る。ともに純冪なら底は同じ行列成分である。逆写像の分母から $J=D+k-\deg_G(df\wedge dY)\le D/L+k/2-1$ を得て、$\mathbb C[f,Y]$ の随伴次数環の有限自由な表示を与えた。非定数元の全最高部に共通する成分は、座標の冪を引く有限回の操作で決まる。$B_p$ ではこれらも階数二を張る。$Y_h$ では $F_Y$ が純冪ならその両母線が残る。
- **[定理48.328–命題48.335](papers/sections/line-filtration.tex)**。$f,Y$ を固定した一般の直線の次数 $\nu=\deg_Z$ で両模型の随伴次数環を決定した。各行・列の多項式全体で分母の同じ等式が成立する。$B_p$ では二つの分母を同時に制限する $Li+j+r\ge0$ から $J$ の上界を改善。三次模型では六次式の切り出しと行列式一の比較により、**最高部の形によらず $J+2<D/3+k/2$**。三次模型で直線の無限遠点が動けば、その位置は $f,Y$ の片方だけで決まる。
- **[補題48.336・定理48.337](papers/sections/line-linear.tex)、[定理48.338・系48.339](papers/sections/line-pencils.tex)**。任意の二つの独立な一次形式が生成する多項式環で、相殺後にも分母の等式が成立する。四成分の全一次結合の最高係数の型を同時に決定した。$Y_h$ では二型、$B_p$ では $F=f/Y^L$ として $F(Y+S(1/F))^L,\ Y+S(F),\ F$ の三つの変数で同次数の比を表せる（$S(0)=0$）。
- **[定理48.340–系48.344](papers/sections/line-centres.tex)**。無限遠点の軌跡が曲線なら両模型とも母線か双次数 $(1,1)$ にまず絞られ、全ての非定数 $H\in\mathbb C[f,Y]$ の最高部に標準次数の半分を超える重複度で現れる。三次模型で全一次形式の最高部が $R_0=Z/(f^{1/3}Y^{1/2})$ の冪の定数倍なら、各一次形式と $f,Y$ は有限自由射を与え、六次式の最初の差に二つの可能性がある。最大の $\nu$ を全同型で最小化した後もこの仮定を満たすなら最大値は三十以上。固定点の場合と曲線の場合の双方で (P) は未解決。
- **[補題48.345–定理48.347](papers/sections/line-descent.tex)**。両模型とも任意の二つの一次形式の多項式環で非定数元は $\nu>0$。曲線中心で初項を一度消した後、母線では二型（最小化した同型）、双次数 $(1,1)$ では三型に絞った。後者では二変数の交換が必要になると際限なく次数が下がるため、一度も交換は起きない。
- **[定理48.348](papers/sections/line-norm.tex)**。三次模型で一成分 $a$ の初項が $\gamma R_0^{6s}$ なら、$a=0$ 上の同じ行の他成分のノルムは $Y=0$ の枝を分けて取ると $\beta^3t^{\pm1}$、$t=(f+2+Z)/2$。$f=0$ で $z=Z/Y$ を添加すると $\beta^2$。枝を合わせた平面上では $\beta^6$ となる。
- **[定理48.349・補題48.350](papers/sections/line-thirty.tex)、[補題48.351](papers/sections/line-smooth.tex)、[定理48.352・系48.353](papers/sections/line-wall.tex)**。系48.344の等号配置で $l=c-b$、$B=(b+c)/2$ とすると、$l$ の十二乗根で規格化した $B$ と右下成分の展開における最初の非定数係数の添字は $2,3,4,6$ に限られる。重み $(5,3,4)$ の節曲線で上界十を得てから、斉次局所冪零導分の不変曲線の滑らかさと重みを変えたときに現れる尖点で八以上を排除した。
- **[補題48.354](papers/sections/line-two-poles.tex)、[定理48.355・48.356](papers/sections/line-ruling-final.tex)、[定理48.357–48.359](papers/sections/line-ruling-powers.tex)**。両模型で二つの極における Laurent 係数の整除性と微分の次数を比較し、母線の整数型のうち分母が $c_*$ の場合と、双次数 $(1,1)$ の階数二を排除。母線の冪型では二変数の交換と三重被覆上の加法群作用により重根に絞り、次の相殺の初項まで決定した。
- **[定理48.360で母線の冪型を排除](papers/sections/line-ruling-exclusion.tex)**。両模型で最大直線次数を全同型について最小化する。冪型なら平方根の二枝での消滅位数による下界 $7I/20$ と反復微分による上界 $W_0/3$ が $I\ge W_0>0$ に反する。この段階で母線に残るのは $U_*=\alpha c_*^{j+1}/d_*$ の整数型。この整数型を定理48.383以降でさらに絞る。
- **[定理48.363](papers/sections/line-conic-one.tex)・[定理48.364](papers/sections/line-conic-roots.tex)で双次数 $(1,1)$ を両模型から排除**。最大直線次数の最小化は不要。[命題48.361](papers/sections/line-conic-pole.tex)の次数評価と、二重被覆上の不変曲面の二点における消滅位数を使う。重みが二以上でどの二つも互いに素なら、[補題48.351直後の別証](papers/sections/line-smooth.tex)で座標軸の外での滑らかさと不交性も得る。従って曲線中心の排除には母線だけを調べればよい。
- **[定理48.365・系48.366](papers/sections/line-six.tex)**。三次模型の上の四候補すべてで最初の係数対の像の閉包は直線。添字六では共通因子は重み九のものに限り、両係数は $Y$ の非定数多項式である。
- **[定理48.369](papers/sections/line-binary.tex)・[定理48.371](papers/sections/line-binary-next.tex)**。三次模型で一般二次曲面上の最高二元形式を同時に三通りに表示する。全一次形式の $\mathbb C(f)$ 有理根の和集合は高々二点。独立な二つの一次形式が生成する環の非定数元で取ればちょうど一点または二点。[定理48.372・系48.373](papers/sections/line-cusp.tex)で尖点を残す重みは全てに共通して $6N$ または $5\nu$。
- **[定理48.383で平行移動なしの母線を排除](papers/sections/line-pole-next.tex)**。[定理48.374](papers/sections/line-ruling-pole.tex)の三つの場合のうち第三は[定理48.379・48.380](papers/sections/line-ruling-parity.tex)、第二は定理48.381で排除。第一の有限降下では補正項の次数が最後に終端の次数を超える段に戻ると、最高重みの下界が微分の上界に反する。
- **[定理48.395で両模型の曲線中心を全て排除](papers/sections/line-fixed.tex)**。周囲が $G$ と同型なら、四成分の最大直線次数を全同型で最小化すると一般の直線の無限遠点は固定される。非零平行移動の後、[定理48.390](papers/sections/line-shift-descent.tex)の二次式のうち $L=1$ は [定理48.392](papers/sections/line-shift-linear.tex) の二次曲線上の Laurent 展開で排除。$L\le0$ は [定理48.393](papers/sections/line-shift-small.tex) で $s=2$ に絞り、[定理48.394](papers/sections/line-shift-graded.tex) の八生成元と二通りの次数評価で排除した。
- **[定理48.396](papers/sections/line-fixed-initial.tex)・[定理48.401](papers/sections/line-fixed-boundary.tex)で固定点の初項を三型に帰着**。$m>n\ge l>q>0,\ T=m+q=n+l$。四初項の超越次数一・二の両方で、重み $T$ 未満の関係式 $R$ は $a-\kappa d_0^j,\ bd_0^i-\kappa c^j,\ c^u-\kappa d_0^v$ のいずれかに取れる。[定理48.397](papers/sections/line-fixed-width.tex) の指数幅の別証には数値条件があるが、[補題48.398–399](papers/sections/line-fixed-pencil.tex) の軌道の鉛筆でその制限を全て外した。
- **[定理48.402・系48.403](papers/sections/line-fixed-kernel.tex)**。全三型で $R$ と全ての非定数 $H\in\mathbb C[f,Y]$ の最高部 $P_H$ を殺す最高導分がある。核は二変数多項式環で、核での $R$ の指数は初項での重複度 $K$ と等しく、$\mathrm{wt}(P_H)\le(T-1)K$。超越次数一の初項は鉛筆の基点に来ない。
- **[定理48.404・命題48.405](papers/sections/line-next-rings.tex)**。$R$ の重みを実際の直線次数 $w$ に下げた三つの次数環を単項式環として決定した。新たな重複度の評価と [補題48.406–408](papers/sections/line-next-orbits.tex) の被覆上の不変因子を使う。
- **[定理48.409](papers/sections/line-next-cyclic.tex)・[定理48.412](papers/sections/line-next-charts.tex)**。第一型と第二型 $i=0$ は共通の半不変式があり、$R$ について一次なら剪断後に単項式の比となる。第二型 $i\ge1$ で $c_*$ を解く場合は $c_*=\lambda d_*^A R_*^k$ に取れる。第三型は $b_*=\lambda t_*^A R_*^k$ または $R_*^a=\lambda t_*^b$ に帰着した。いずれも初項の必要条件であり、固定点の排除と (P) は未解決。
- **[定理48.413・系48.414](papers/sections/line-next-tower.tex)・[定理48.415](papers/sections/line-next-adjacent.tex)**。第三型の全指数で、$c,d$ の関係式を有限回補正すると、剪断後の $(b/d)_*$ は $t_*,(P_k)_*$ の単項式になる。次数差 $D_k=\nu(P_k)-\nu(\partial_cP_k)$ は真に減少し、$v\ge u+2$ なら $D_k\ge2$、$v=u+1$ なら $D_k>(u-g_1)/(u-1)$。停止段は四初項の超越次数が一なら次の微分次数が $n$ 以上になる最初の段、二なら二つの初項が独立になる段。
- **[定理48.416・系48.417–418](papers/sections/line-next-after.tex)**。第三型の超越次数二では、停止後の $b$ の一次式 $Q$ の初項は $\mathbb C(t_*,R_*)$ 上代数的である。さらに一次式を補正し、分母指数 $J$ を含む停止条件に高々 $n+D-2$ 段で達する。これらの必要条件からの固定点の排除が残る。
- **[定理48.409](papers/sections/line-next-cyclic.tex)・[定理48.419–420](papers/sections/line-next-power.tex)**。第一型の高次で二つの非対角成分が同時に現れると $D_4$ 曲面上に非自明な斉次加法群作用が生じるので排除できる。$R_*^h$ が行列成分の初項に比例する場合は一度補正した後も二項式の関係がある。
- **[定理48.523–529](papers/sections/line-off-power.tex)**。第一型で四初項の超越次数が二なら、非対角成分の純冪 $v_*\sim R_*^h,\ h\ge2$ は $h=2,\ N=3$ に限られる。[定理48.421](papers/sections/line-next-power.tex) で扱った六組に加えて、分母のない一次項と高次の補正も含む。この一組でも補正後の $z_*\sim X_*T_*^2,\ 2\nu(T)/x=t>2/3$ は排除した。他の候補の実現は未決。
- **[定理48.530–533](papers/sections/line-off-cubic.tex)**。この $H=2,\ N=3$ で交換 $T_*^2\sim X_*$ を除いた。一次項も引いた後の $X_*T_*\sim z_*$、$X_*^2T_*\sim z_*^2$、$X_*T_*\sim z_*^2$ の三つで次の補正と次数を制限した。
- **[定理48.463](papers/sections/line-diagonal-special.tex)**。第一型で四初項の超越次数が二なら、対角成分の純冪 $z_*\sim R_*^H,\ H\ge2$ を全て排除した。[定理48.420](papers/sections/line-next-power.tex)、[定理48.425–427](papers/sections/line-diagonal.tex)、[定理48.428](papers/sections/line-diagonal-four.tex)、[定理48.440–443](papers/sections/line-diagonal-small.tex) で $(k,H,N)=(2,2,3)$ に帰着。[定理48.457–系48.460](papers/sections/line-diagonal-last.tex) で決まる二重根から二つの非対角成分を交互に補正し、負冪の損失と二根のノルムで残る一組を排除した。非対角成分の純冪と超越次数一にはこの結論を用いない。
- **[補題48.429・定理48.430–431](papers/sections/line-third-pole.tex)・[定理48.432–433](papers/sections/line-third-odd.tex)**。第三型の四初項の超越次数二で、定理48.416の最初の一次式 $Q$ について全指数で $Q_*$ が $\mathbb C[t_*^{\pm1},R_*]$ 上整。従って $L>C$ ならこの環に属する。$Q=d^J\xi-\lambda R^p$ で定理48.433の条件下では、環に属さない場合は $Q_*^h\sim t_*^{he/g}$ に限る。
- **[補題48.434–命題48.436](papers/sections/line-mixed.tex)・[定理48.437](papers/sections/line-mixed-small.tex)・[定理48.438–439](papers/sections/line-mixed-descent.tex)**。両模型に共通して、最大直線次数を最小化し定理48.396の剪断を施した四初項の超越次数が二なら、全ての独立な一次形式の組 $g,h$ で $\partial_{g,h}$ の最高導分の核が共通。全ての $\operatorname{gr}_\nu\mathbb C[g,h]$ がここに入る。他の座標への一律の拡張は主張しない。
- **[定理48.515–系48.517](papers/sections/line-common-linear.tex)**。両模型の三型で、最大直線次数を最小化し定理48.396の剪断を施した座標では、独立な一次形式の組に付随する最高導分の核は全て共通となる。超越次数二の定理48.439に加え、一でも [補題48.444–系48.446](papers/sections/line-common.tex)・[定理48.464–467](papers/sections/line-common-rest.tex) と第二型の $i=0,\ j=1$ および $i=j\ge2$ の消滅位数の比較を使う。この系で扱うのは階数二である。
- **[補題48.518–定理48.522](papers/sections/line-general-kernel.tex)**。同じ座標で第一型と第三型の共通核は四成分の張る空間を保つ全ての非零線形導分に及ぶ。第二型の $i\ge1$ では $\lambda_\zeta=0$ の半単純な非零線形導分まで拡張した。
- **[定理48.448・系48.449](papers/sections/line-field-chain.tex)・[定理48.450–系48.453](papers/sections/line-field-plane.tex)**。三型、四初項の超越次数一・二を通じて、平面の最終段の後、$\mathbb C(c,d)$ 上の $\xi=b/d$ のモニック多項式の補正は高々 $n+D-1$ 回で超越的な初項に達する。終端の多項式次数は $E=\gcd(g,w)\deg\Phi/I$ で、最高導分が初項を動かす正則函数の最小 $\xi$ 次数に等しい。代数的初項の整性も同じ一変数函数 $\Phi$ の極で判定できる。[定理48.456](papers/sections/line-field-index.tex) は各段の拡大次数を次数群の指数と一変数函数体の拡大次数の積に分解する。
- **[定理48.472–系48.474](papers/sections/line-field-laurent.tex)**。三型で一次式の補正が $d$ の冪だけを分母として超越的な初項に達する必要十分条件は、$E=1$ かつ適切な被覆で $d_*\sim t^q$。そのとき $q=UI$。$c_*,d_*$ が独立なら第二型で、$b$ の補正多項式は $c$ について二次以上であり、最高係数の有理近似条件と全係数の行列の階数条件が成り立つ。
- **[定理48.475–478](papers/sections/line-field-bounds.tex)**。同じ局所化で補正が完了し $c_*,d_*$ が独立なら、$B_p$ の明示した例外以外で最高係数の近似の分母次数を $K+1$ から $K$ に下げられる。さらに $b_*=\kappa c_*$ のときは剪断後の $(b-\kappa c)_*\sim c_*^2/d_*^{K+1}$ が必要。二根の合流点で消滅位数を比較すると、さらにある $i\ge3$ で $\operatorname{ord}_0 C_i\le(K+1)(i-1)$ が必要となる。
- **[補題48.479・定理48.480](papers/sections/line-field-contact.tex)**。第二型で $b_*=\kappa c_*$、$c_*,d_*$ が独立、$d$ の冪を分母とする一次補正が完了する場合を扱う。$q=\nu(d),\ \nu(c)=Kq+v$ と書く。平面曲線との接触から補正多項式の最初の面を制限する。
- **[定理48.481–482](papers/sections/line-six-fibre.tex)**。三次模型の $K=1$ で中心上のノルムと微分を使い、$v=3,4$ を個別に除く。重根を許す。
- **[定理48.483](papers/sections/line-field-higher.tex)・[補題48.484](papers/sections/line-shift-start.tex)・[定理48.485](papers/sections/line-field-shifted.tex)**。上の仮定で双曲線上の終結式の指数幅から両模型の $v=2,3$ を除く。補助次数を半整数にして三次模型の $v=4$ も全て除く。従って **この場合、三次模型は起こらない**。
- **[補題48.493・定理48.494](papers/sections/line-edge-unit.tex) でこの比例の場合を両模型で全次数排除した。** $B_p$ で $d=\infty$ のチャートを貼ると、穴あき平面への射 $(Y,Z+1)$ が延びる。第三ホモロジーの原始性と代数的 $K_1$ の局所化・底変換・射影束公式から、全切断で $c(0)$ は一つの非零定数となる。非被約な底にも適用できる。ところが [定理48.488](papers/sections/line-edge-one.tex) の切断環と [定理48.492](papers/sections/line-edge-graded.tex) の随伴次数環ではその初項が普遍商束の最高 Chern 類に比例し、非零である。
- **[定理48.495](papers/sections/line-edge-unit.tex)**。同じ一次補正と独立性の下で、比例を仮定しなくても $B_p,\ q=2L_p$ なら $v=2,q-1$ のいずれか。根のスキームを $K+1$ 本の式から復元し、$c(0)$ を消去して $L_p\le(\deg_c P)^K$ と重み付き上界を得た。$v=q-1,\ b_*d_*^i\sim c_*^j$ なら $L_p\le\binom{j(K+1)-i+K}{K}$。$j=1,i=0$ では [定理48.488](papers/sections/line-edge-one.tex) の必要な長さ $\binom{2K+2}{K+1}$ の半分しかなく、別証明になる。
- **[定理48.496・系48.497](papers/sections/line-edge-unit.tex)**。$B_p,\ q=2L_p,\ v=q-1$ で上の一次補正が完了し $c_*,d_*$ が独立と仮定する。$j\ge2$ で、$c$ の重みを $l/q$ から $K+1$ まで上げて初めて競合する高次項の $c$ 次数は $qj(K+1)$ を超え、切断の式には寄与しない。$i=K\ge2$ なら全ての $j$ 次より高い項が切断の式から落ち、$L_p\le j^K$。
- **[定理48.498](papers/sections/line-edge-determinant.tex)**。同じく $B_p,\ q=2L_p$ で、切断環と $p$ の根の環の二つの表示の余法束の基底変換の行列式は、重根を含めて非零定数。相対接束の二つの表示を代数的 $K_1$ と行列式関手で比較する。
- **[定理48.501](papers/sections/line-edge-period.tex)**。第二型で一次補正が $d$ の局所化で完了し、$c_*,d_*$ が独立な $B_p,\ q=2L_p$ を考える。任意の $K$ で、$p$ の原始関数の根上の値の差は、切断方程式を積分した多項式 $\Psi$ の値の差と、共通の符号と $2\pi\sqrt{-1}\,\mathbb Z$ を除いて一致する。二切断を結ぶ三鎖を両模型で構成する。
- **[補題48.499・定理48.500](papers/sections/line-edge-potential.tex) と定理48.501**。上の仮定で $K=1$ なら $v=2,q-1$ の双方で $i=0,\ j=L_p$。$x=H_0,y=H_1$ とし $F_1=\Phi_x,F_0=\Phi_y$ と書くと、$\Phi=T(x+a y)-y/\gamma,\ a\ne0,\ \deg T=L_p+1$ の一形のみが残る。余法束の行列式と三鎖の積分により $L_p=3,\ j=3\deg g\ge6$ の例外は排除される。この段階で残る形も系48.505で排除する。
- **[命題48.502・系48.503](papers/sections/line-edge-winding.tex)**。$Y=d=0$ 上で $c$ のノルムは $\gamma^{L_p}(1+Z)^{\pm1}$。上の $K=1$ の場合で $v=q-1$ なら、二つの座標の合成から得る多項式のトレースは非零。さらに $\deg_c P=j$ なら $v=2$ を排除でき、$v=q-1$ でも二つの次数が $2$ 以上 $L_p-2$ 以下となる。切断に寄与する部分 $P^\circ$ の次数と $P$ 全体の次数は区別する。
- **[定理48.504–506](papers/sections/line-edge-pole.tex)**。定理48.495の仮定の下で $K=1$ を両方の $v$ で排除した。一般の $K$ について $P$ の係数 $([c^m d^{-e-h}]P)_{m\ge1,\ 1\le e\le Km,\ 0\le h\le K}$ の列階数は $K+1$。共通分母の各根での長さと極位数を無限遠の相殺と比較する。切断のポテンシャル $\Psi$ の Hessian と $H_K$ を除いた Hessian はともに一般点で非退化。
- **[定理48.507–系48.509](papers/sections/line-section-residue.tex)・[定理48.510](papers/sections/line-section-small.tex)**。$B_p$ で行列成分 $d$ の初項が $Z^{L_p}/f$ の定数倍となる場合を、他の成分への条件なしに排除した。$q=2L_p,\ d_*\sim Z^{2L_p}/(fY^{L_p})$ でも $fd$ が $f=0$ 上で中心以外に切り出す曲線は $(Z+1)/Y=Q(Y)+\alpha_i$ の形で、例外面上の $d=0$ に垂直成分はない。そこでの $c$ の各指数は非零整数で和は $\pm1$。
- **[命題48.511–定理48.513](papers/sections/line-section-parts.tex)・[定理48.514](papers/sections/line-section-orbits.tex)**。$B_p$ で $d_*\sim Z^{2L_p}/(fY^{L_p})$ も全次数排除した。残余成分での $a$ の展開を巡回被覆に持ち上げると、重複度 $m$ は非正次数の部分の安定化群の位数となる。極の共役を数えて三通りに絞り、最後の $L_p=5$ を交叉スキーム上の合同式で除く。[定理48.472](papers/sections/line-field-laurent.tex) の一次補正が $d$ の局所化で完了し、$c_*,d_*$ が独立な場合は、$B_p$ で全て排除された。切断のポテンシャルを使う議論はこの結論には不要である。
- **[定理48.552・系48.553](papers/sections/line-cubic-exclusion.tex) で三次模型の $d_*\sim Z^6/(f^2Y^3)$ を全次数で排除した。** 他の成分の初項に仮定を置かない。[定理48.539](papers/sections/line-cubic-pell.tex)の Pell 方程式と [二端の近似根](papers/sections/line-cubic-primitive.tex) から、[定理48.549–550](papers/sections/line-cubic-volume.tex) で一般のレベルの六根の差を評価する。二端で異なる基底を使っても $Y,Z,X$ を調整した後の $f$ による余りの最高次数は共通である。次数の和が $n$ に達する可能性を末尾の桁だけで排除し、二次関係式の最高項から矛盾を得る。有限計算を併用する。**両模型の固定点三型で、独立な $c_*,d_*$ と一次補正の $d$ の局所化での完了は両立しない**（[定理48.472](papers/sections/line-field-laurent.tex)、[定理48.514](papers/sections/line-section-orbits.tex)）。
- **[定理48.561](papers/sections/line-power-zero.tex) で $B_p$ の $d_*\sim Z^{2L}/f^2$ に対し二枝での $f$ の位数が等しい場合を排除した。** [定理48.554](papers/sections/line-power-two.tex) の修正前の一般の切断の正規化で、二枝の位数は必ず $k,2L-k$、$1\le k<L$。等しいと仮定し、[留数](papers/sections/line-power-residue.tex)・[局所交叉](papers/sections/line-power-local.tex)・[定理48.558](papers/sections/line-power-cylinder.tex)・[補題48.559](papers/sections/line-power-double.tex) から円筒に直線を一本加えて平面を作れる場合を [定理48.560](papers/sections/line-power-beta.tex) で除く。$c$ の位数が零のとき自己交叉には $-2m_i\ell_i$ が残り、負の自己交叉と両立する。残る場合は各例外直線でのノルムと根の重複度の比較、最後に三枚の局所被覆で矛盾を得る。
- **[命題48.562・系48.563–564](papers/sections/line-upower.tex)**。両模型の従属する二成分で一次補正が $d$ の局所化で終わるなら、標準表示で最後の負冪は $b_*$ を与える項より大きい分母を持つ。
- **[定理48.569](papers/sections/line-power-face.tex)**。$B_p$ の $d_*\sim Z^{2L}/f^2$ で $h=L-k>0$ とする。[命題48.565・定理48.566](papers/sections/line-power-trace.tex)で二枝の指数の和は一、$\beta=B(u,0,0)$ は恒等的には零でない。短い枝の指数が非零なら $(p,\beta)=1$。[補題48.567・命題48.568](papers/sections/line-power-scale.tex)で長い枝を二段階に拡大し、$X$ を消去して $f=VY^h$ とした $f^2d$ が $Y$ の負冪を持たず、零次で $Z^{2L}$ と $V Z^L(Z+1)^h$ の二項だけを持つことを示した。長い枝で単元の位数が零でも成立する。[定理48.570](papers/sections/line-power-end.tex)では $f^iY^{-j}Z^l$ に対して $kj+hl\le 2Lh$、等号は $Z^{2L},fY^{-h}Z^{L+h}$ の二項だけである。一般の $f$ で長い枝の $Y$ の零の位数の和は $k$、$Z$ の極の位数の和は $h$。二乗型の全面排除は未了。
- **[定理48.571・系48.572](papers/sections/line-power-short.tex)**。同じ仮定で零切断に例外直線がないとき、すなわち $(p,\beta)=1$ なら、一般の $f$ で $Y$ の零の次数は短い枝・長い枝・円筒内の順に $k,k,2h$。$\mathcal D=f^2d$ の $Y$ の最大分母指数は $h$ で、$[Y^{-h}]\mathcal D$ は定数倍を除き $f(Z(Z+1)-f)^h(Z-J(f))^k$ の形になる。ただし $k>1,\ h=1,\ \deg\beta=1$ では最後の因子を $t^k=f$ 上で一次式の共役積に替える。
- [定理48.489–491](papers/sections/line-edge-repeat.tex) の反復と [定理48.492](papers/sections/line-edge-graded.tex) の根の座標の初項の同定は、仮定した表示のもとでの追加の構造である。比例する場合の排除には不要で、これらの表示の実在も主張しない。
- **[定理48.454–455](papers/sections/line-third-repeat.tex)・[補題48.468–定理48.471](papers/sections/line-third-increase.tex)**。第三型、超越次数二では分母指数 $J$ を保つ全補正で整性が続く。最初の増加量を決める項の $R_*$ 指数が $a=0$ なら全範囲で $L'>C$ の下で環に属する。$a\ge1,\ U\ge5$ なら $L'$ の大小によらず整で、$L'>C$ なら環に属する。[補題48.534・定理48.535](papers/sections/line-third-small-jump.tex) と[小指数の評価](papers/sections/line-third-low.tex)により $U=3,4$ および $U=2,\ r\ge6$ でも $L'>C$ なら同じ環への所属を得る。系48.538では $J\le U+2$ または $r\le U+1$ の下で、初回 $a=0$、以後 $a=0$ または $(a,i)=(1,0)$ の増加を任意回扱う。所定の位数条件を満たす純冪の場合には $v\ge u+2$ または $U=u=2,\ \alpha>q$ で、$a=0$ の増加を任意回まとめられる。
- **三次模型の型 (ii)**。[尖点と直線次数の間の重み](papers/sections/line-cusp-next.tex)を独立な二つの一次形式が生成する環全体で調べた。最後の重み $\rho_0>5/3$ は達成され、奇整数でなければ全ての最高係数の $f$ 指数が $[-\nu/3,-\nu/4]$ に入る。固定点での非同型判定は未解決。
- **[定理48.300・系48.301](papers/sections/minimal-double.tex)** により、$B_p$ または $Y_h$ が $G$ と同型なら、どの同型でも修正前の環の非定数元は標準次数四以上である。$B_p$ の例外面の標準次数は $D\ge3L+1$（$L=M-1$）。$L\ge5$ または最大極 $m\ge4$ なら $D\ge3L+2$。$B_p$ で $D=3L+1$、または $Y_h$ で $D=7$ なら最小標準次数はちょうど四。(P) は未解決。
- **[定理48.295](papers/sections/unipotent-horizontal.tex)** で、非自明な線形加法群作用とその自己同型による共役の一般軌道上で一次以下の函数は、修正前の環では定数に限る。標準次数に制限はない。[両側からの作用の不変函数と係数の微分](papers/sections/unipotent.tex)、[零の上の二枝と補間](papers/sections/unipotent-vertical.tex)、異なる次数の交換を使う。行・列の作用にはさらに二次までの排除がある。
- 証明の入口は[中心との交点と負指数](papers/sections/minimal-centre.tex)、[巡回被覆と三次の一意性](papers/sections/minimal-cyclic.tex)、[極の不等式](papers/sections/minimal-log.tex)、[無限遠の点とモノドロミー](papers/sections/minimal-point.tex)。[定理48.288](papers/sections/minimal-exchange.tex)の後、[一般切断の二表示](papers/sections/minimal-line.tex)、[曲線中心](papers/sections/minimal-line-centre.tex)、[二重点](papers/sections/minimal-a8.tex)、三重点の順に調べる。
- **[定理48.265](papers/sections/minimal-sections.tex)・[定理48.268](papers/sections/minimal-fibres.tex)** は (P) の未決二模型に共通する。周囲が $G$ と同型なら、修正前の最小標準次数とその一つ上、または最小軌道次数の函数の二次曲面への制限は三形に限られ、修正前の滑らかな切断の二次コホモロジーは因子類で生成される。無条件の非同型判定は未了である。
- [第15節](papers/sections/positive.tex)・[第16節](papers/sections/holes.tex)で、アフィン化との差は互いに交わらない滑らかなアフィン直線に限られ、差を持ち得るのは $A$ 型だけと示す。
- [第17節](papers/sections/reducible.tex)で可約ファイバーがある全ての場合を扱う。二つなら可約値の比を反転で割ったものが完全不変量。一つなら平面内の $\mathbb C^*$ の埋め込みを用いて厳密性・同型・追加で除ける直線を判定する。抽象データからの実現には周囲の三次元多様体 $G_F$ が $G$ と同型という条件が残る。
- [第18節](papers/sections/fricke.tex)と[第19節](papers/sections/nodal.tex)で、無限遠に沿って零因子の射影閉包が滑らかな二次式を比較する。無限遠が横断する滑らかな二円錐曲線なら $D_4$ 型の五次元族を Fricke 方程式で分類できる。既約一節点曲線なら $D_5$ 型の一般曲面を持つが、どの射影 SNC 模型でも厳密性は実現できない。この障害は任意の $r\ge5$ について $D_r$ 型の一族に及ぶ。
- [第19節](papers/sections/infinity-degree.tex)では無限遠の閾値と射影ファイバーを使い、[正規](papers/sections/normal-cubic.tex)・[非正規](papers/sections/nonnormal-cubic.tex)の三次の場合を含め、$D_r$（$r\ge5$）と $E$ 型では全ての座標で次数四以上が必要と示す（定理19.11）。最高次部の対数標準閾値は $2/d$ 未満である。
- [第20節](papers/sections/base.tex)で、可約値がない輪型について、単元の取り替え $t'=\kappa t^{\pm1}$ が一般点上で有限個に限られることを示す。例外は二列の $A$ 型のうち両方の方程式が二項式で係数が単項式になる場合である。
- [第21節](papers/sections/ruling.tex)と合わせると、$E$ 型の同型候補は有限個で、$D_r$ 型（$r\ge5$）では各系列の回転指数の解が空、一点、全整数のいずれかに限られる。後者の自己同型群の有限性は二重切断の係数の零点で判定できる。この補助的な比較だけでは実現を判定できない。
- [第22節](papers/sections/parabolic.tex)・[第23節](papers/sections/charge.tex)・[第24節](papers/sections/signed.tex)で三次コホモロジーの消滅から各局所モノドロミーの階数の和を求め、無限遠の固定部分と両端の符号付き置換を制限する。
- **[定理27.1](papers/sections/quartic.tex)で $D_4$ 型の全体が第18節の五次元族に一致することを示す。** [第25–26節](papers/sections/words.tex)で全ての有限値にわたる一つの方程式を作り、三つの鉛筆の四次判別式から次数を決定する。除く因子は滑らかで、全ての同型が $G$ に延長する。
- [第28節](papers/sections/axes.tex)で二列の周囲の座標環を二本の有理曲線から復元する。[第29節](papers/sections/binomial.tex)では第20節の二項式の場合にアフィン化を同型で分類する。従って可約値なしの輪型で全空間の同型が誘導する底の変換は常に有限個である。実現問題の一部は第42節へ、直線除去は第48節へ進む。
- [第30節](papers/sections/constant.tex)で分岐値が有限部分で衝突しない高階数の $D_r$ 型を二通りに絞る。[第31節](papers/sections/six.tex)の両端の移動格子の原始性と[第32節](papers/sections/vertex.tex)の付値による射影性の障害で、**分岐値の衝突がない $D_r$ 型（$r\ge5$）を全て排除した**。第31節では $E$ 型の無限遠の作用も放物部分群の Coxeter 元に制限する。
- [第33節](papers/sections/collision.tex)で分岐値の衝突は唯一の有限値で起こり、開曲面の二次ホモロジーへの作用はそこで無限位数であることを示す。[第34節](papers/sections/deeper.tex)の二次式の鉛筆と[第35節](papers/sections/growth.tex)の無限遠での下界から、固定直線を持つ場合だけが残る。
- [第36節](papers/sections/four.tex)では零に向かう四根を Weierstrass 多項式で切り出し、Fricke 三次曲面への局所的な帰着で排除する。[第37節](papers/sections/line.tex)と[反復の計算](papers/sections/lineend.tex)、[第38節](papers/sections/double.tex)で固定直線を扱う。**定理38.3により $D_r$（$r\ge5$）が実現すれば、分岐値の差の平方の唯一の零点は重複度五以上で、そこで少なくとも五つの退化値が零に集まる。** 固定直線が単純な場合と重複する場合に分けた必要条件であり、第40節で両方を排除する。
- [命題37.4](papers/sections/remainder.tex)で単純な固定直線の二つの軸を比較し、余分な平面を持たない場合を排除した。[第39節](papers/sections/weight.tex)で重複直線の $p=1$ を排除し、[定理40.1](papers/sections/logslope.tex)では根の周期の対数微分を用いた。**$r\ge6$ で分岐指数は $5\le e\le49$、単純な固定直線なら $r=5$ も含めて $e\le20$ となる。** $D_5$ の重複直線では $e-2p\le41$ で、系40.3により規格化後の Laurent 多項式の指数が有界である。
- [定理42.14](papers/sections/torsor-recognition.tex)で、穴あき平面上の代数的主加法群束の全空間が $G$ と双正則同型（同値に代数的に同型）となる必要十分条件は零化イデアルの余長一と示した。曲線上の有限スキームへの変形と閉完全球面の移送を用いる。$X_*$ は実現しない。
- [定理42.18・系42.19](papers/sections/axis-bv.tex)で $G_{j,s}\simeq G$ は $j=1$ と同値。[開部分だけの実現](papers/sections/monomial.tex)は $j\equiv\pm1\bmod s$。有限被覆上の標数二の BV 障害と[両軸の場合の随伴公式](papers/sections/plane-toric.tex)を併せ、一列は無条件で (I)(II) と許される直線除去に分類した。
- [定理48.77](papers/sections/line-bv.tex)で直線型の他列は $t$ 次数一のみで、$V_1$ と全ての $J_h$ を排除。[系48.83](papers/sections/polyrow-recognition.tex)により非アフィン二列は $c\ne0$ の $X^\circ$ のみ。$(2,2,0)$ はなく $(3,1,0)$ は一次のみ。二項式のアフィン化の実現は一値なら $j\equiv\pm1\bmod b$、二値なら第二行のみ。
- [命題48.84](papers/sections/single-end.tex)は単独端が零の上でも単純であることを示す。$(2,1,1)$ の零の上では周囲の環の候補は有限個で、$MN\le4$ または一方の正の位数が他方を割る場合は[系48.90](papers/sections/zero-bounded.tex)、両列で位数がそれぞれ一様なら[体積形式による制約](papers/sections/zero-jacobian.tex)で多項式グラフへ帰着した。
- [定理48.116・系48.117](papers/sections/zero-separation.tex)で、アフィン二列の $(1,1,2),(2,1,1)$ について零上の分離条件 (E) を長さによらず証明した。同じ列の同方向の二端は必ず不分岐である。二つの横断面の交点数と、一般ファイバーの根で消滅の重複度を指定した平面多項式の補間を用いる。
- $(1,1,2)$ の二値が $0,c\ne0$ なら、[二列を同時に多項式グラフにする同型](papers/sections/zero-two.tex)により常に $U_{D,B}$ に帰着する。
- [第43節](papers/sections/standard.tex)で、周囲の曲線 $\Gamma$ が標準双曲線と同値な一列の場合を完全に分類した。Jung--van der Kulk の分解を双曲線の両端の極の位数で追うと、端の条件から自己同型は三角変換一回とアフィン変換の合成に限られる。**結果は $G=\{AB=PQ-1\}$ で $y=pq+c$、(I) $p=P+\gamma,\ q=Q+H(P)$、(II) $p,q$ がともに一次式（四次元族）の二つの正規形で、条件は $y|_\Gamma$ の零点の単純性だけ（定理43.3）。** 同型判定と除去直線も決めた。端の条件のない任意の平面埋め込みに対する双曲線予想は未解決。
- [第44節](papers/sections/characterization.tex)で、楕円型の分類が周囲の多様体の内在的な性質（有理性、階乗性と自明な単元、$\bar\kappa=-\infty$、$e=L^3-L$）しか使わないことを確かめ、**楕円型の開部分を持つそのような三次元多様体は $\mathrm{SL}_2$ に限る**ことを示した（定理44.1）。$G_F$ はこれらを満たすので、双曲線予想は「非標準な $G_F$ は楕円型の開部分を持たない」と同値になる（系44.2）。一列の型ではこの特徴付けは成り立たない。
- [定理40.5](papers/sections/special-cost.tex)で有限非零の衝突を排除した。従って高階数の $D_r$ が実現すれば $s=0$ に限られ、[第41節](papers/sections/bounded.tex)の規格化、平方条件と交換で開部分の同型を判定できる。$E$ 型では注意31.4の格子の計算だけから非存在は導けない。
- [第45節](papers/sections/rows.tex)で束型、直線型と $U_{D,B}$ を調べた。端の型 $(2,2,0)$ は必ず束型（命題45.10）。[第46節](papers/sections/polyrow.tex)で多項式グラフの列を $G_F$ に帰着し、標準双曲線なら (I)(II) が残る。$\varphi(0)=0$ の場合も含めて厳密性を判定する。[第47節](papers/sections/local.tex)で各正規形を比較し、[定理47.35](papers/sections/exclude-iii.tex)が (III) の射影 SNC 模型を余次元二の除去後も排除する。
- [第48節](papers/sections/criterion.tex)で二列の厳密性を調べる。直線を除く場合は[定理48.7–8](papers/sections/removal.tex)で除去と両立する表示を選び、[定理48.9](papers/sections/nonaffine.tex)で三系列に絞る。[定理48.11、系48.12](papers/sections/nonaffine-iso.tex)で三系列を分離し各系列内の同型を決定した。後二系列の実現はそれぞれ $X_*\simeq G$ と $V_1\simeq G$ に同値であり、ともに実現しない。一般の二列のアフィン化の同型は系48.13で有限回の交換と係数比較に帰着する。
- [定理48.17–20、命題48.23](papers/sections/affine-ends.tex)でアフィン二列を調べる。$(2,1,1)$ で有限端が非零値にある場合は (P) を証明した。$(1,1,2)$ の二つの非零値では各々で単独の単純零端にできる。三極の二次式に対する次の境界計算は、周囲による排除と独立な必要条件である。
- $(1,1,2)$ の二値が非零で $M+N>2$ なら、[定理48.34・系48.36](papers/sections/two-value-extension.tex)で開埋め込みが周囲に一意に延びる。[定理48.114・系48.115](papers/sections/lens-sheaf.tex)により、[貼り合わせ](papers/sections/quadratic-rows.tex) $Z_k$ は $k=0$ のときに限り $G$ と双正則同型である。正の距離の $U_k$ と距離零の逆数を含む模型は $G$ に開埋め込みを持たない。$(+)$ は $U_{D,B}$ となる。残るのは [距離二の修正](papers/sections/two-values.tex) $B_\varphi$ の認識のみであり、長さは $(M,1)$、$M\ge4$（交換を許す）。$M=N=1$ は二項式で扱う。
- $(2,1,1)$ の有限端が零の場合、[座標の変更](papers/sections/plane-reparam.tex)と[補題48.97・定理48.98](papers/sections/plane-gap.tex)に加え、[節点の排除](papers/sections/node.tex)と[定理48.101–104](papers/sections/special-intersection.tex)により、多項式グラフへの帰着が残る最小表示は $(M,N,R,S)=(2,4,2,3)$ だけである。$(2,3,4,5)$ では分岐指数二と三をともに排除した。分裂節点の付値多角形は正の格子点を含めず、指数三で滑らかな場合の交点数の行は整数基底にならない。[定理48.105–109](papers/sections/cubic-ambient.tex)で三次模型 $Y_h$ の例外面付き同型を決定。$h=z^3+pz+q$ では $(p,q)$ に対する重み $(2,3)$ の $\mu_8$ 作用で割る。周囲だけで $G$ と同型なら[定理48.212](papers/sections/cone-fourth.tex)で例外面の方程式の標準次数は七以上。同型の存否は未決定。
- [命題48.26–30](papers/sections/three-quadratic.tex)では三極の二次式の候補間の同型を判定し、長さ三を排除した。[補題48.44–命題48.48](papers/sections/three-retraction.tex)では三極の高次の方向を離散化し、単調区間を与えた。[命題48.31](papers/sections/zero-weights.tex)で零上の衝突を根の位数により制限する。
- [命題48.50–56](papers/sections/three-wall.tex)で三極の二重根による支持函数の降下を第三の極の重みの先まで延ばした。補正項の重みが追いつく最初の点でも降下できるが、無限反復は未証明。
- [定理48.57–65](papers/sections/quadric-orbits.tex)で $B_\varphi$ の例外面を動かす加法群の一般軌道上での例外面の方程式の次数を $M-1$ 以上とした。[定理48.125](papers/sections/translation.tex)で全ての長さについて $D\ge2(M-1)$ を得た。各段階で平行移動に不変な二次式を用いて展開係数の分母を除き、一般軌道の射影を三通りに絞る。曲線中心は直線か双次数 $(1,1)$ に限る。[定理48.66](papers/sections/quadric-matrix.tex)で $Z_k$、$k>0$ の四つの行列成分が円錐曲線について全て一次以下となる可能性を排除。
- [命題48.129](papers/sections/equal-row.tex)で $B_p$ の等号 $D=2L$（$L=M-1$）には、無限遠の中心が点、最大の極の位数 $m\ge4$、行比の展開の $m-1$ 次で最初の単純極、修正前の面で $(af^m)|_S$ が $YQ^m$ の定数倍、という条件を得た。[命題48.164–系48.166](papers/sections/equal-resultant.tex)で行・列の終結式の相反性と根の展開から、さらに $\beta=1$、$p$ に重根があり、$(2L-1)m\ge L^2+3L-1$ が必要となる。これらは下記の等号排除の途中の制約である。
- [定理48.138・系48.139–140](papers/sections/orbit-product.tex)で、両模型の任意の同型について、一行を固定する標準加法群の軌道上で一次以下の非定数函数は全て修正前の面で極を持つと示した。列でも成立し、係数と例外面の方程式に次数制限はない。[命題48.130・系48.131・命題48.132](papers/sections/row-surface.tex)の一般ファイバーの降下を、[補題48.134–命題48.136](papers/sections/orbit-linear.tex)の傾きの簡約、二つの円錐の比較と、命題48.137の平面曲線の重複度の比較で拡張した。修正前の非定数函数の軌道次数は二以上で、最高係数の重みにも上界がある。軌道次数二なら全てのファイバーが整となり、判別式の鉛筆の有限の各元は行の函数体で非平方である。
- [定理48.153・48.163](papers/sections/quadratic-bound.tex)で、修正前の函数 $g$ が軌道上二次なら、$F=\delta^2g$ と $H=(\delta g)^2-2Fg$ の一方は簡約した行の大きい側の座標について三次以上となる。等しい極は[射影平面上の束](papers/sections/quadratic-plane.tex)と[初項の重複度](papers/sections/quadratic-low.tex)で除かれる。[補題48.141–143](papers/sections/quadratic-orbit.tex)の重みと直線の分離、[判別式の一次の場合](papers/sections/quadratic-pencil.tex)、[二つの座標の積](papers/sections/quadratic-split.tex)、[モニックな場合](papers/sections/quadratic-monic.tex)、[行と列の併用](papers/sections/quadratic-normal.tex)、[二次形式と分岐](papers/sections/quadratic-form.tex)、[平方の場合](papers/sections/quadratic-square.tex)に証明を分けた。
- [定理48.179](papers/sections/cubic-orbit.tex)で、両模型のいずれかが $G$ と同型なら、任意の行列座標で一行または一列を固定する標準加法群作用について $R\cap\ker\delta^3=\mathbb C$ と示した。[重み付き射影平面と最高係数の根](papers/sections/cubic-weighted.tex)、[三根での評価の次元](papers/sections/cubic-evaluation.tex)、[三次曲面と二重被覆](papers/sections/cubic-surfaces.tex)、[二次曲線上の中心と四次被覆](papers/sections/cubic-centers.tex)を用いる。系48.180の三次元以下という評価を定理48.277で一次元以下に強めた。系48.180により軌道次数三から五の函数のファイバーは例外面全体を含む値を除き整である。同型の存在自体は未決定。
- [命題48.181](papers/sections/equal-cubic.tex)で、$B_p$ の等号 $D=2L$ なら $m\ge5$ であり、行比を規格化して二次の項を除くと必ず三次の項が残る。二つの展開で係数の指数の両端を評価し、一次の排除を使う。
- [補題48.182–定理48.184](papers/sections/equal-contact.tex)で、$p$ の重根の有無によらず等号を排除した。$B_p\simeq G$ ならすべての同型で例外面の方程式の標準次数は $D\ge2L+1=2M-1$。双次数 $(2L,2L)$ の曲線の種数と無限近点での交点数で $L\ge2m-4$ を得る。留数形式が最後の例外曲線上でさらに一つの交点を強制し、系48.166と矛盾する。
- [定理48.185・補題48.186–187](papers/sections/simple-row.tex)で、両模型とも、どの行列座標でも同じ行や列の両成分がともに単純な極を持つことを排除。標準次数には上限を置かない。例外面上の直線族の交点で持ち上げの差を計算し、複比から軌道上一次の函数を作る。
- [補題48.188・定理48.189・系48.190](papers/sections/conic-poles.tex)で、無限遠の中心が双次数 $(1,1)$ なら最大の極は三位以上。$B_p$ で曲線中心なら $D\ge3L+1$、直線中心なら $D\ge4L+1$。二位の極の排除に定理48.179と五関係の最高部を使う。
- [補題48.191・定理48.192](papers/sections/contact-bound.tex)で、共変な一円板の展開から最高次の曲線への接触が移らない場合に、最後の最高係数の無限遠での零を評価。$h=1,\ m\ge5$ で接触が移れば、$D$ によらず接触の大きな成分が一意に決まり、双次数の和は三以下。$D\le2L+1$ なら母線は除かれる。
- $B_p$ の $D=2L+1$ では、[定理48.200](papers/sections/odd-exclusion.tex)で二円板を、[定理48.229](papers/sections/odd-projection.tex)で先行する非零の定数項を排除。[定理48.221](papers/sections/odd-leading.tex)の最高係数と[系48.223](papers/sections/short-polar.tex)による $h>1$ の四候補を、[切断の種数と終結式](papers/sections/odd-four.tex)、[二つの行比の差](papers/sections/odd-tangent.tex)、[重根と極の引き下げ](papers/sections/odd-simple.tex)で全て排除した。定理48.239–241により $h=1,\ N=L,\ 4\le m\le\min(8,L+2)$ で、もう一方の比は一次または二次から始まる。
- **[定理48.244](papers/sections/odd-exact.tex)で $D=2L+1$ も排除した。** $B_p\simeq G$ なら全ての同型で $D\ge 2L+2=2M$ となる。命題48.242では第二行を固定して $c$ の負冪を使わずに $b$ の極を下げる。残る二次のグラフでは補題48.243の補助重みで矛盾を得る。
- **[定理48.262](papers/sections/cartier-degree.tex)** で、$B_p\simeq G$ なら全ての同型で $D\ge2M+1$（標準次数は系48.301で強化）。一行または一列を固定する一般軌道上でも例外面の方程式の次数は $2M-1$ 以上。留数への Cartier 作用素と[定理48.179](papers/sections/cubic-orbit.tex)を使う。円板の数・先行する定数項によらず、[系48.258](papers/sections/even-disc.tex)の九通りも全て除かれる。
- **[定理48.263](papers/sections/cartier-degree.tex)** でさらに $D$ は $M^{4/3}$ の正定数倍以上。$L=M-1$、行列成分の最大の極を $m$、修正前の環の非定数元の最小標準次数を $\mu$ とすると $D+1/m\ge(\mu+2)LM/(2L+1)$。最小次数の一般切断の負定値部分から $L-1\le b_2^-(2,\mu)$ を得る。右辺は射影完全交叉の負指数。いずれも草稿での必要条件で、全次数での非同型は未証明。
- $Y_h\simeq G$ のとき、各行列成分の極の位数 $m$ は [切断の種数](papers/sections/cone-genus.tex)と[定理48.213の分岐計算](papers/sections/cone-polar.tex)から $2m\le(D-1)^2,\ 5m\le2D(D-1)$。さらに[定理48.218・系48.219](papers/sections/cone-curve.tex)より、無限遠の中心が曲線なら、最大位数を $m$ として $D\ge\max(13,3m+1)$。
- 七次で最大位数が十三以上なら[命題48.214–217](papers/sections/cone-monomial.tex)から $m=14,16$ のみ。行列成分の非零一次結合は全て正の偶数位の極を持ち、初項は $v$ の冪の定数倍。十六位で分岐が一つのグラフに集中する五配置と、[研究ノート](01_research_notes.md)で接線が異なる三配置を除外。十三未満も含め七次全体の排除は未了。
- [命題48.196](papers/sections/cone-six.tex)と[定理48.199](papers/sections/cone-trace.tex)で六次の極を七通りに絞り、[補題48.203–204](papers/sections/cone-six-leading.tex)で異なる極を処理。残りの三重の場合は [二位の差](papers/sections/cone-six-jets.tex)、[四位の差](papers/sections/cone-six-four.tex)、[非定数の剰余](papers/sections/cone-nine.tex)で五次項が出ないことを示す。[補題48.209–定理48.212](papers/sections/cone-fourth.tex)で四重の場合も排除。いずれも草稿の証明で、七次以上の実現は未決定。
- [定理48.72–73](papers/sections/exchange-degrees.tex)と[定理48.74–75](papers/sections/exchange-cubic.tex)の次数制約は周囲のシンプレクティックな判定と独立である。$B_\varphi$ が実現すれば、どの行列座標でも除く因子の方程式 $t$ の標準次数は三以上となる。
- [命題48.76](papers/sections/quadric-point.tex)で $B_\varphi$ の極の最大位数を最小にしたとき、中心が点で行列成分の初項が生成する環の超越次数が二なら、行・列の変換を経て三種類のいずれかの二項関係を得た。超越次数一も残る。
- [第49節](papers/sections/involution.tex)で $V_1$ を $\A^3$ の二重被覆 $(t-m)^2=Y(1+uW)-W+\kappa$ と表し、分岐曲面の Picard 群が零（滑らかなアフィン二次曲面は $\Z$）であることを示した。対合による解釈と系48.78の非同型の証明を区別する。
- [第50節](papers/sections/gaaction.tex)で二列の表示から $\delta t=xu$ を満たす加法群作用を得る。同じ開部分でも表示を交換すると固定直線の本数が変わり、一次の作用に共役でなくなる（命題50.8）。
- [定理51.3](papers/sections/summary.tex)は **アフィン二列の表示に関する仮定 (P) だけを残した条件付き完全分類** である。抽象同型を問題とするので (P) では埋め込みの取り直しを許す。命題48.14は固定した周囲での検査に使う。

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

単元階数一の輪型のうち、アフィン二列での実現問題が未完成。各結果は草稿での証明であり、先取性の判断は保留している。[toric4-mirror](https://github.com/uedakazushi/toric4-mirror) の研究モノグラフの代数幾何の部分と関係するが、この研究では wrapped HMS を前提としない。

## 組版と検算

[第44節の検算](scripts/check_intrinsic_open.py)は `python3 scripts/check_intrinsic_open.py`（SymPy、最適化なし）で実行する。導手の二重被覆・発散二根の最小幅の局所例、根の周期の積の恒等式、三角形から4回までの全節点細分、符号付き置換192個、次数5・6・8の判別式の具体例を確認する。種数二の二例についても臨界長 6、両端での判別式の極位数 3 と頂点の局所式を検算した（v0.115）。一般の幾何的な証明の検証とは区別する。

LuaTeX-ja、Harano Aji、BibTeX を含む TeX Live と latexmk を使う。リポジトリ直下で次を実行する。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/sl2-logcy.tex"
python3 scripts/check_swap.py
python3 scripts/check_elliptic.py
python3 scripts/check_cycle.py
python3 scripts/check_recognition.py
python3 scripts/check_node.py
python3 scripts/check_standard.py
python3 scripts/check_two_row.py
python3 scripts/check_poly_row.py
python3 scripts/check_local.py
python3 scripts/check_involution.py
python3 scripts/check_ga.py
python3 scripts/check_etype.py
python3 scripts/check_etype_width.py
python3 scripts/check_cubic.py
python3 scripts/check_exchange.py
python3 scripts/check_affine_ends.py
python3 scripts/check_fixed_steps.py
```

出力は `build/sl2-logcy.pdf` と `build/sl2-logcy.synctex.gz`。VS Code ではリポジトリ全体を開き LaTeX Workshop の既定レシピを使う。[検算](scripts/check_swap.py)は Python 3 と SymPy（1.14.0 で確認）を使用する。二つの除算の剰余、交換と逆写像、Jacobian イデアルを有限範囲で確認する。一般の証明は第6節にある。 [楕円型の検算](scripts/check_elliptic.py)では鎖の多重度と切断の係数、五次式の行列式表示、判別式の次数と最高次係数を有限例で確認する。 [輪型の検算](scripts/check_cycle.py)では Fricke 方程式と対合、節点の二次式の変換、円錐曲線束の行列式と平方完成を記号的に、付値の傾きの不等式と四次判別式の次数・最高次係数を有限範囲で確認する。第30–32節では分裂座標のノルム、偶数階の六例、例外型の部分図形、頂点での変数変換と持ち上げの指数の不等式を確認する。第33–35節では一般のノルムと逆変換、二次式の鉛筆と両軸の判別式、四次被覆での重みの置換を検算する。第36–38節では Vieta 変換、正則函数の漸化式、四次 Pfaffian、二度目の除算と判別式を記号的に、次数の上界を有限範囲で検算する。二軸の変換での臨界値・交代行列と、第40節の鏡映による根の置換・数値評価、第41節の規格化、座標交換、対角変換の恒等式も確認する。 [認識問題の検算](scripts/check_recognition.py)では第42節の $\mathbb G_a$ 作用の局所冪零性、Čech 類・留数・長さ、$V_1$ の二つの表示、二系列の方程式と留数を記号的に、第28節の制約を満たす規格化と周期の双線形形式の階数を有限範囲で確認する。 [標準双曲線の検算](scripts/check_standard.py)では補題43.4をランダムな語で、定理43.3の両端のベクトル・(II) で $\deg h\ge2$ が落ちることを記号的に、命題43.5の同型を陰方程式で確認する。 [二列の検算](scripts/check_two_row.py)では第45節の $\mathbb G_a$ 作用・Čech 類・留数・長さ・零化イデアルの一次の部分をランダムな $(e,f)\le(3,3)$ で、$e=f=0$ の $\mathrm{SL}_2$ への同型、第三行と $(2,2,0)$ の例の留数、直線型の剥がしによる同型とその逆写像（$i\le4$）をイデアルの所属で確認する。 [多項式グラフの列の検算](scripts/check_poly_row.py)では第46節の二つのグラフの列の端の数え上げ、$\{uY=F\}$ への同型と逆写像、正規形 (I)(II)(III) の列の長さ・$E$ の成分数・両端の極の位数・(III) の両端の比の一致を確認する。 [局所模型の検算](scripts/check_local.py)では直線型の根の積の不変性と座標交換、(III) の $p\ne0$ 部分が一列の開部分と一致すること、系47.11の $\lambda\Omega_4$ と重み付値（ランダム五例）、二つの枝の接触の位数 $n-1$、(II) の第二列の根の集合を保つ変換が位数八の群に一致することを確認する。 [対合の検算](scripts/check_involution.py)では $V_1$ の二重被覆表示、分岐曲面の滑らかさとグラフ・直線の分解、$1+uW$ の単純零点、一次の対合の接空間の固有値を確認する。 [$\mathbb G_a$ 作用の検算](scripts/check_ga.py)では標準的な作用が多項式で両チャートと群の法則を保つこと、一次の導分 $\delta_0,\delta_c$、(I)(II)(III) の導分の型、$\sigma(0)=(0,u_0)$ での単純極を確認する。 [$E$ 型の検算](scripts/check_etype.py)では系31.3の表を再計算し、$E_6,E_7,E_8$ の表の全ての $T_\infty$ について、定理22.1（階数和・整数上の和・部分局所系）、両端の系31.3、$r_\infty\le2$ を満たし有限の特異値が節点だけのモノドロミーのデータを乱数の共役（固定種）で見つける（注意31.4）。

[三次式の列挙](scripts/check_cubic.py)は標準ライブラリのみで境界配置を二面体群で割った14通りに絞る。[座標交換](scripts/check_exchange.py)は SymPy で二列の長さの積が $1,2,3$ の場合の有理函数の恒等式を確認する。二交換を一組として $5,6,4$ 組でそれぞれ倍率を除き座標が戻る。 [アフィン二列の検算](scripts/check_affine_ends.py)は二次形式の恒等式と交換不変性、三極の二次関係、25点以下の分割に対する個数の制約、二値の交換列の位数和と等方射線の位数の有限例、三次の座標交換の恒等式、円錐曲線の二対合と座標変換・固有方向、二次曲面上の直線を移す式、三極の交換方向・第三の極の先の傾き・長い列の次数と指数幅の有限例、二次曲面の射影の恒等式を調べる。貼り合わせの族の標準次数三について、$1\le k\le20$ で重みと不等式の有限例を調べ、$k=1$ では交換式から両端の展開を再計算し、二段の消去を記号的に確認する。

[周囲の検算](scripts/check_recognition.py)は零の上の局所方程式、整数不等式の有限範囲と部分集合の比較、順序付き二重被覆の恒等式と二指標の合同条件も調べる。定理48.116については格子三角形の個数、整数部分の恒等式、分岐指数100までの剰余の評価を検算する。層の存在や交叉の論証はこの計算の対象外である。

[節点の検査](scripts/check_node.py)は Python 3 の標準ライブラリで有理数を厳密に扱う。補題48.100では左右の折れ線がつながる組がなく、命題48.102ではつながる三組が全て整数格子の条件に違反する。命題48.103では自己交点数の負が26にならないことを検査する。定理48.104では、分岐指数二と三でそれぞれ15組と10組の交点数の原始性を満たす道が全て閉多角形に $(1,1)$ を含むことを検査する。表と検査の上限・遷移は原稿に記した。

[三次模型の検算](scripts/check_recognition.py)は SymPy で二次錐上の次数環の三生成元の持ち上げ、臨界集合の局所式、三次多項式の規格化の恒等式を確かめる。同じスクリプトで定理48.110の小さい重み九通りの表と二項式の一致を検算する。定理48.118では二種類の指数条件で59組の重みを調べ、非零となる三次 Taylor 項の空間12個を有理数上の行列計算で表と照合する。定理48.125で用いる二次式の微分、次数を下げたときの値、根の差の二乗和を $r=1,\ldots,17$ で調べる。命題48.129–132については最初の極の合同条件、曲面上の変数変換42通り、降下と分母の次数の数値的不等式を有限範囲で検算する。補題48.134–命題48.137に関し、零での補間の最後の補正を十通り、行列の復元と最後の列交換の式を記号的に、二直線の数値条件を $4\le\ell\le60,\ 1\le r\le60$ で調べる。

軌道上二次については随伴行列と Jacobian の恒等式、終結式の相反性の例（$4\le m\le9$）、二軸の数値条件（偶数 $4\le\ell\le80$、共通重複度 $1$ から $60$）、極の下界の丸め（$3\le L\le200$）も検算する。さらに五つの先頭単項式と S 多項式の恒等式、三次の場合の座標変換、四次の場合の無限遠の係数、判別式の偏極を記号的に検算する。命題48.167の剰余と三次式、命題48.170の次元表と区分的な重みの端点、二つの二次式と中心の有理函数、四次式の逆数変換を検算する。二つの展開の指数は $4\le m\le100$、算術種数の不等式は $1\le s\le100$、境界の交点数と根の位数は $5\le m\le50$、最後の係数の冪は $5\le m\le9$ の例で調べる。さらに直線族の複比、双次数の種数不等式、五つの S 多項式、二円板の不変式、六次の場合の係数と臨界直線のチャートを検算する。系48.195の交換後の支持は $2\le s\le500$ で確認し、定理48.199の七通りも列挙する。これらは一般の証明の代用にはならない。

定理48.200の補助重みは $2\le s\le50$ で指数を列挙し、二つの三重根の係数を記号計算する。定理48.201の種数公式は $1\le m\le100,0\le j\le200$ の範囲で照合し、系48.202の全候補を列挙する。六次については三次の方向を求める線形条件と四重の核、補題48.205の A–G の消去と指数集合、補題48.206の第二の重みの範囲、補題48.208の係数恒等式を検算する。 命題48.214の三表は許容指数・傾斜・核の基底を再計算し、命題48.217の五配置では Taylor 係数の核とグラフの冪による整除性を検算する。研究ノートの三配置の核と係数の位数も照合する。定理48.222の二つの変数変換を $3\le L\le10$ で記号計算し、系48.223の四通りを列挙する。 補題48.226の四次式を $3\le N\le10$、補題48.228の重みを $m\le10$ で検査した。命題48.230の上側三つの極の種数を $3\le L\le99$ で検算し、命題48.233の補助重み、命題48.236の平方根の二次展開と係数消去、命題48.237の二項展開（$3\le L\le37$）を照合した。

[命題48.242–定理48.246](papers/sections/odd-exact.tex)の検算は、最高係数の指数差、接触の不等式、二種のグラフと補正単項式の恒等式を含む。偶数次数では $5\le m\le50,\ 3\le L\le30$ で重みの差と次数の絞り込みも確認する。これらは証明中の一部の計算の検査である。

[命題48.247–系48.258](papers/sections/even-disc.tex)には同じスクリプトの check_even_disc を使う。変数交換の指数、三重根の重み、$4\le m\le80,\ 3\le L\le30$ の範囲の分母と逆向きの候補、小さい極と種数評価の有限部分を確認する。

[命題48.261](papers/sections/cartier-degree.tex)の検算は同じスクリプトの check_cartier で行う。$3\le L\le10,\ 1\le n\le5,\ a\le4Ln$ で $a\ge L+1,\ 0\le b\le2a-(L+2)n$ を満たす241,608組を有理数で検査する。標数1009と2017では端点を含む計12例で多項式を直接掛け、非零係数の間隔と補う単項式を調べる。

同じスクリプトの check_minimal_log で定理48.278の二つの Cartier 係数と有限体上の点数を六標数、計60例で比較する。check_minimal_and_rank で命題48.264の重み20,964組、定理48.265の辺の指数と標数1009の逆多項式の係数、定理40.10の多項式の符号と階数六の最後の二組を検算する。対数 BMY の適用、整数係数の特殊化、Hodge 型の議論はこの計算の対象外である。

check_five は第40節の階数五の数値候補、二種類の重みの式、$e=7,9,11$ で分母100以下の傾き、および四つの方向での Gram 行列の平方完成を検査する。一般の不等式と等号の排除の証明は[本文](papers/sections/collision-five.tex)にある。

[例外型の付値の検算](scripts/check_etype_width.py)は Python 3 と SymPy を用い、系31.3の放物部分図形、各鎖の判別群の生成元と基本重みの整数係数を走査する。命題31.7の下界表と第一列の等号、注意31.14で使う三つの最大位数と逆行列の行ごとの評価を確認する。さらに単純鏡映で全根を列挙し、次数の比較に使う正根数・二次形式の恒等式・最小重みの寄与を照合する。対数変形・正規性・周期の接触次数はこの計算では検証していない。

19本の検算と定理48.535の区間計算は v0.115 で実行した。v0.119 の二乗の初項の論証はこれらの計算の対象外である。定理48.570の指数の比較は別に、$3\le L\le84$、$1\le h<L$ で $0\le2j\le l\le 2L$ の整数対を $(kj+hl,j\bmod h)$ で分け、各組が高々二項で $l$ が相異なることを確認した。[固定点三型の検算](scripts/check_fixed_steps.py)では第一型の四乗の境界値と二面の指数、第三型の小指数三組の両端と分配条件886,406例、第二型の反復交換の指数条件315,900例と軌道次数の重複がないことの有限例を確認した。さらに被覆55例の指標と指数、22,621通りの拡大次数と次数差の列で式の等号と段数の評価、対角成分と最初の分母増加の境界値を照合した。二次補正のノルムの不等式9,900組と単項式のときの体拡大次数31,590組も有理数と整数で検算した。さらに二根の終端の式1,100組、$U=5$ の三境界、最高係数の不等式1,834,596組（両上界を満たすもの1,129組）を照合した。最高係数の分母の例外に関する9,147組と二次項の微分評価65,090組も照合した。二根の合流点での厳密不等式を49,296組の有理数で、座標変換と二根の恒等式を $1\le K\le7$ で SymPy により照合した。平面曲線の接触については格子三角形805組、最初の面の不等式22,615組、種数の評価29,596組と二次曲線の係数の不等式も照合した。指数幅については $1\le N\le64$ で47,224組と変数変換・上位係数消去の恒等式4本を照合した。補助次数では最初の面の不等式1,239組と終結式の幅と交点数の比較34,353組、終結式の変数変換5例を検算した。次の補正では分母の不等式136,160組と交点数の比較50,778組、$K=3$ の境界の数値条件を照合した。中心の最高部の方程式では $\kappa=\lambda=1,\ K=1,2,3$ の標準単項式を有理数体上で数え、長さ $6,20,70$ と二つの最高 Chern 類の $K+1$ 乗の非消滅を照合した。$K=1$ では初項の三候補の二乗と、節点での接触の重み $9/4$ の具体例も確認した。重根のある長さ六の商環で、ノートの行列式の逆元が三次になることも三候補で照合した。さらに指数一の終結式、切り詰め498組、指数二の小さい幅6組、三回目の符号15式と反復の符号11式の多項式係数、$6\le K\le200$ での終端の三項を確認した。切断環の整数重みへの変換は $1\le K\le30,\ 1\le j\le10,\ 0\le i\le K$（$j=1$ は $i=0$）で上界を一つ超えた最初の長さを使って確認し、半分の長さを与える恒等式も照合した。定理48.496の一次分母を払った後の剰余は $1\le K\le3,\ 2\le j\le4,\ 0\le i\le K$ の27組で記号計算し、補助重みの差の恒等式も検算した。定理48.501の座標変換とヤコビ行列式、円筒での引き戻し、三次式の原始関数の剰余、$1\le K\le5$ かつ $0\le m\le4$ での $\partial_{H_i}\Psi$ の係数を検算した。さらに定理48.500の係数の符号二組、系48.497での二次曲線との交点数の整数候補、$m\le15$ での $\Phi_x,\Phi_y,\partial_y F_2$ の係数を照合する。定理48.500の本文中の SymPy 計算は分子の符号の証明の一部で、同じ計算をこのスクリプトに含めた。定理48.504と系48.505では切り捨ての恒等式9組、半整数重みの評価、最後の狭義不等式1,694,760組を検算した。定理48.514では $2\le r\le100$ で軌道の不等式と整数条件、最後の次数五の場合の二つの式と $15\le M<5000$ での奇数倍の評価を検算した。これらの有限検算は一般の証明の代用にはならない。

[三次模型の検算](scripts/check_cubic_pell.py)は `python3 -B scripts/check_cubic_pell.py` で実行する（Python 3.8 以上、SymPy）。次数六の剰余、系48.541の九組、定理48.542の判別式と級数係数、定理48.544の消去式と両端の基底、系48.545の二行を照合した。本文中の二つの有限計算は Python 3.8 以上の整数演算だけで再現できる。九組と二行はいずれも中間の候補で、各々の仮定の下で全て排除される。定理48.550の有限計算は同じスクリプトの後半の `finite_ranges`。微分を固定したまま最高係数の指数 $b$ を整数として動かす。両端で組の大きさが一の22組、一端で三かつ $0\le m\le24$ の421,690組、一端で三かつ $m\ge25,\ n\le150$ の6,491,954組が、極位数と $Y$ の最高次数の必要条件で全て消える。各範囲の途中の個数も照合した。定理48.549と、下限を得た後の定理48.551の議論は次数を打ち切らない。定理48.552の検算は同じスクリプトの short_suffixes にある。末尾65組の最大の $g$ は24。相補的な次数の条件で五組、近似根の条件で一組となり、反対側の最大公約数で排除される。

~~~sh
sed -n '/^\\begin{verbatim}/,/^\\end{verbatim}/p' papers/sections/line-cubic-primitive.tex | sed '/^\\begin{verbatim}/d;/^\\end{verbatim}/d' | python3 -B -
~~~

定理48.535の証明中の有理区間計算は Python 3 の標準ライブラリだけを使う。リポジトリ直下で次を実行すると、$(U,u)=(2,2),(3,3),(4,4),(4,2)$ の順に区間数 76,623、119,345、17,777、62,124 を得る。ここでは全区間を覆うことが証明の一部である。

~~~sh
sed -n '/^\\begin{verbatim}/,/^\\end{verbatim}/p' papers/sections/line-third-small-jump.tex | sed '1d;$d' | python3 -B -
~~~

両側からの作用、二重点の恒等式、交換の漸化式と次数評価の有限例、巡回置換の不変部分、三次の重複度行列と合同式、分岐指標・整数交叉行列・二成分の有限範囲の検算、二つの分母と次数の不等式・自由基底の剰余類の検算を check_recognition.py に含めた。さらに二つの半群の生成元、六次式の二軸の合同、形式根の切り出しと行列式の数値例を確認した。check_line_pencils では二つの原始函数、三種類の有理函数の次数、二元の次元評価の判別式、六次式の差の合同、行列式を保つ変換と三十以下の次数候補を検査した。check_line_descent で両軸の恒等式と重根を含む長さ、曲線中心の次数比較の有限例、補助曲線の判別式・二重点、上界十での七つの添字を照合した。check_line_wall で二つの微分の増分から来る不等式、トーラスで消える低重みの単項式の組、重み十八の例外の係数を検算した。check_line_poles で二つの極の不等式、冪の交換と平方根の例外における数値評価を有限範囲で検算し、定理48.359の四つの持ち上げを境界の重みと内部の一例で記号計算した。母線の整数型で代入前の極を含む整除性の例、平行移動の閾値、二枝の指数幅と有理数の不等式、双次数 $(1,1)$ での二つの閾値も有限範囲で検算した。check_line_next で最大の極の単項式の独立性、二点での評価の有限例、平行移動の恒等式と尖点の重みを検算した。check_line_ruling_chain では奇数の場合の曲線への代入、二直線の比較の因数分解、反復する極の下界と平行移動後の交換式・降下の有限例を照合した。check_line_terminal で終端の評価と被覆の恒等式、次数の逆転と二次式の不等式の有限例、二つの極の変数変換を検算した。check_line_fixed で二次曲線の平方完成と交換、八生成元の最高部と16の恒等式、重み25までの半群の表示と二つの次数上界を検算した。check_fixed_kernel では $n\le50$ の条件を満たす10410組で座標点の商の位数を確認し、境界の二つの表示と $1\le j\le6, 1\le h\le4$ での剪断・巡回被覆の恒等式を検算した。check_next_rings で二種類の持ち上げの恒等式、二面の指数、第二型の例外の整数条件、第三型の不等式と剪断後の項数を有限範囲で照合した。check_next_tower で平面の弧の三つの次数と微分次数、$2\le u\le6,\ u+2\le v\le10,\ 1\le g_1\le5$ の互いに素な $u,v$ から始まる初段と一部の次段で、標準単項式の剰余・原点での位数・不等式を照合した。check_adjacent_tower で $2\le u\le8,\ 2\le g_1\le9$ の初段と次段の数値条件、共役点の一次不等式、整性の数値評価、例外の最大極での下界を有限範囲で照合した。check_first_power で $D_4$ 被覆の恒等式、二つの交換の数値条件、$3\le H\le120,\ 3\le N\le80$ での六組、分母の反復の有限例と $X^H$ を含む補正を照合した。ファイバーの木の議論や局所冪零性はこの計算では検証していない。LuaLaTeX と BibTeX で PDF と SyncTeX を生成した。最終ログに未定義の参照・引用はなく、SyncTeX の圧縮データを検査した。検証環境では TeX Live の形式ファイルとキャッシュの場所を一時指定した。VS Code の画面操作、全証明の独立査読・形式検証、新規性の確定は未実施。
